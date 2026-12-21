#ifndef SPINE_BiplanarRegistration_REGISTRATION_DRR_H
#define SPINE_BiplanarRegistration_REGISTRATION_DRR_H

#include "itkImage.h"
#include <itkRigid3DTransform.h>
#include <array>
#include <cstdint>
#include <vector>
#include <string>
#include "spine_registration_drr_export.h"

namespace SPINE
{
namespace REGISTRATION_DRR
{
using RegistrationPixelType = std::int16_t;
using RegistrationImageType = itk::Image<RegistrationPixelType, 3>;
using ImageType3D = RegistrationImageType;
using PointTypeITK = itk::Point<double, 3>;
using Rigid = itk::Rigid3DTransform<double>;
using DRRImage = itk::Image<float, 3>;
using MaskImage = itk::Image<unsigned char, 3>;

/// @brief Align a 3D computed tomography (CT) volume with two 2D X-rays.
///
/// Registration estimates where the CT anatomy sits relative to the cameras.
/// A rigid pose has three translations and three rotations: the anatomy can move
/// and turn, but cannot stretch. The AP (front-to-back) and lateral (side) views
/// observe the same anatomy. Both must share a common, stationary bone frame.
///
/// @par How the two stages work
/// 1. ComputeInitialPose() uses three anatomical points marked in all inputs.
///    A single pixel gives a direction but no depth. The second view lets us
///    estimate depth and fit a starting pose without reading CT intensities.
/// 2. RegisterBiplanar() simulates an X-ray from each camera and adjusts the
///    same pose until the simulated images better match the measured images.
///    An external CT-to-bone pose can replace stage 1.
///
/// @par Coordinate conventions
/// - A name AToB maps a point expressed in frame A into frame B. Translations
///   and physical points use millimetres. Bone is the shared reference frame,
///   not a voxel index system. Camera-to-bone transforms are supplied by the caller.
/// - Each camera has its origin at the X-ray source. Positive Z points towards
///   the detector; X follows increasing columns and Y increasing rows.
/// - Use rectified images, stored as width x height x 1. Pixel (0, 0) is the
///   first pixel centre, independent of the ITK region start or physical origin.
///   Convert CT voxel indices to physical points with TransformIndexToPhysicalPoint.
/// - Pixel coordinates, calibration and masks must describe the same grid.
///   Cropping or resizing may invalidate the original DICOM calibration.
///
/// @par Example with optional segmentations and manual calibration
/// @code{.cpp}
/// using namespace SPINE::REGISTRATION_DRR;
/// BiplanarRegistration::Options options;
/// options.apMask = CreateRegistrationMask(apSegmentation);
/// options.lateralMask = CreateRegistrationMask(latSegmentation);
/// BiplanarRegistration registration(apK, lateralK, options);
/// const auto seed = registration.ComputeInitialPose(
///     imageAP, imageLateral, apToBone, lateralToBone,
///     ctLandmarks, apLandmarks, lateralLandmarks);
/// // Inspect seed.rayGapMm and seed.rmsPixels before refinement.
/// const auto result = registration.RegisterBiplanar(
///     imageCT, imageAP, imageLateral, apToBone, lateralToBone, seed.ctToBone);
/// // Check result.status, both NCC values and both DRRs before using the pose.
/// @endcode
///
/// @warning A numerical stopping condition is not proof of anatomical accuracy.
/// Inspect alignment in both views, preferably using independent landmarks.
class SPINE_REGISTRATION_DRR_EXPORT BiplanarRegistration
{
public:
    enum class RefinementMethod { Classic, Hybrid };
    enum class LocalMethod { Automatic, Powell, LBFGSB, LBFGS = LBFGSB };
    /// Experimental only. Bounds are per bone-frame axis relative to the seed.
    struct HybridOptions
    {
        unsigned seed = 1729, evaluations = 240, restarts = 1;
        double seconds = 60; // zero disables the wall clock for deterministic tests
        double limitMm = 20, limitRad = 0.2, scaleMm = 2, scaleRad = 0.025;
        bool requireMasks = false, fullResolution = true;
        bool intensityObjective = false; // metric ablation
        LocalMethod local = LocalMethod::Automatic;
        // Optional CT-frame displacement to probe adjacent levels in both directions.
        std::array<double,3> levelOffsetMm{};
        double alternativeScoreGap = 0.01; // exploratory, not an acceptance threshold
    };
    struct Metrics
    {
        std::array<double,2> intensity{{-2,-2}}, gradient{{-2,-2}}, coverage{};
    };
    /// Exclude all nonzero labels and their XY margin (in pixels) from NCC.
    /// Radius zero excludes only labels. A null segmentation disables masking.
    static MaskImage::Pointer CreateRegistrationMask(
        MaskImage::Pointer segmentation, unsigned int dilationRadius = 2);

    /// @brief Pinhole projection parameters for one detector, all in pixels.
    /// A camera point (X, Y, Z) with Z > 0 projects to column fx*X/Z + cx
    /// and row fy*Y/Z + cy. fx and fy are positive focal lengths along columns
    /// and rows. (cx, cy) is where the optical axis intersects the detector.
    struct Intrinsics
    {
        double fx, fy, cx, cy;
    };

    /// @brief Refinement settings. These do not tune the landmark fit.
    /// All steps must be finite and positive. The sweep limit must be nonzero.
    /// The options are copied, but ITK smart pointers share the mask images.
    struct Options
    {
        /// Initial translation per axis in mm at the coarsest level, not a motion limit.
        double translationMm = 8.0;
        /// Initial rotation per axis in radians about the transformed CT centre (0.10 is about 5.7 degrees).
        double rotationRad = 0.10;
        /// Maximum distance in mm between CT samples along a ray. Smaller steps cost more time.
        double rayStepMm = 1.0;
        /// Maximum passes per level. One pass tries both signs of all six pose parameters.
        unsigned sweepsPerLevel = 40;
        /// Optional AP and lateral masks, fully buffered with the same ITK region as
        /// their X-ray. Set sphere pixels to zero to omit them from similarity scoring.
        /// A null mask includes all pixels. Masks do not erase pixels from output DRRs.
        MaskImage::Pointer apMask, lateralMask; // Nonzero includes the pixel.
        HybridOptions hybrid;
    };

    /// @brief Three representations of one alignment, not three independent fits.
    /// ctToAP and ctToLateral map physical CT points to 3D camera coordinates,
    /// not detector pixels. Use Intrinsics for the final projection. ctToBone maps
    /// the same points to the shared frame: ctToBone = apToBone composed with ctToAP.
    struct Pose
    {
        Rigid::Pointer ctToAP, ctToLateral, ctToBone;
    };

    /// @brief Landmark fit and two complementary consistency checks. Smaller is better.
    struct InitialPose : Pose
    {
        /// Closest separation in mm between the two viewing rays for each landmark,
        /// in input order. A small gap alone cannot verify landmark identity.
        std::array<double, 3> rayGapMm{};
        /// Root mean square 2D distance in pixels between the three projected CT
        /// points and their marks, separately for AP [0] and lateral [1].
        std::array<double, 2> rmsPixels{}; // AP, lateral
    };

    /// @brief Outcome of refinement, not an acceptance threshold.
    /// - Candidate: the final search level reached its small-step stopping rule.
    /// - SearchBudgetReached: the last level exhausted its sweep limit with valid scores.
    /// - InsufficientSignal: at least one view lacked a usable score at the last
    ///   search level or at full resolution. Do not rely on the returned pose.
    enum class Status { Candidate, SearchBudgetReached, InsufficientSignal, LocalFailure };

    /// @brief Refined pose, stopping status and full-resolution comparison data.
    struct Result : Pose
    {
        Status status = Status::InsufficientSignal;
        Metrics initial, finalMetrics;
        unsigned evaluations = 0, projections = 0, fineEvaluations = 0, seed = 0;
        double fineSeconds = 0;
        bool atLimit = false, alternative = false, budgetReached = false;
        std::string diagnostic, localSolver;
        std::string verification = "no verificado"; // no independent reference
        /// Normalized cross-correlation (NCC) between simulated and measured images.
        /// +1 means perfect positive linear correlation, 0 no linear correlation,
        /// -1 perfect inverse correlation. -2 is a sentinel, not a correlation:
        /// fewer than 16 included samples or negligible variation in either image.
        std::array<double, 2> ncc{}; // AP, lateral. -2 means unavailable.
        /// Digitally reconstructed radiographs (DRRs): floating-point simulated
        /// projections on each detector grid. Values are integrated relative attenuation,
        /// not CT intensities or display-ready X-ray grey levels.
        DRRImage::Pointer drrAP, drrLateral;
    };

    /// @brief Use automatic DICOM calibration, independently for each view.
    /// @param options Refinement parameters and optional exclusion masks.
    /// Pass Options{} for default settings. Neither image is needed at construction.
    /// Each stage reads DistanceSourceToDetector (0018|1110, mm) and
    /// ImagerPixelSpacing (0018|1164, row then column, mm/pixel) from each
    /// image's ITK metadata dictionary. Both are required; neither PixelSpacing
    /// nor ITK image spacing is a substitute for detector spacing.
    ///
    /// The source-to-detector distance divided by column spacing gives fx;
    /// dividing by row spacing gives fy. The principal point is assumed to be
    /// ((width-1)/2, (height-1)/2), e.g. (511.5, 383.5) for 1024 x 768.
    /// Use manual calibration if the optical axis is off-centre.
    /// @throws std::invalid_argument If a step or sweep limit is invalid.
    explicit BiplanarRegistration(const Options& options);
    /// @brief Use explicit calibration and default refinement settings.
    /// @param ap AP detector intrinsics in pixels.
    /// @param lateral Lateral detector intrinsics in pixels.
    /// Neither view needs DICOM metadata. Useful for synthetic projections.
    /// @throws std::invalid_argument For non-finite parameters or nonpositive focal lengths.
    BiplanarRegistration(Intrinsics ap, Intrinsics lateral);
    /// @brief Use fixed manual calibration for both stages, bypassing DICOM lookup.
    /// @param ap AP detector intrinsics in pixels.
    /// @param lateral Lateral detector intrinsics in pixels.
    /// @param options Refinement parameters and optional exclusion masks.
    /// @throws std::invalid_argument For invalid calibration or options as described above.
    BiplanarRegistration(Intrinsics ap, Intrinsics lateral, const Options& options);

    /// @brief Estimate the starting pose from exactly three corresponding landmarks.
    /// @param ap Rectified AP image. Only geometry and, in automatic mode, metadata are needed.
    /// @param lateral Rectified lateral image with the same requirements.
    /// @param apToBone Rigid transform from the AP source frame to the bone frame.
    /// @param lateralToBone Rigid transform from the lateral source frame to the same bone frame.
    /// @param ctPoints Three non-collinear anatomical points in CT physical coordinates (mm).
    /// @param apPoints AP marks (column, row, 0) in pixels; fractional coordinates are allowed.
    /// @param lateralPoints Lateral marks in the same format and anatomical order.
    /// @return InitialPose with all three transforms, ray gaps and reprojection errors.
    /// Pass its ctToBone member, not ctToAP, to RegisterBiplanar().
    ///
    /// Index i must identify the same feature in all three lists. Each pair of
    /// marks defines two rays. Their closest points give a midpoint in bone space.
    /// A rigid fit aligns the CT triangle to these midpoints, then a local search
    /// reduces the projection errors in both images. Masks are not used here.
    ///
    /// @throws std::invalid_argument For missing or invalid images, required DICOM
    /// values or transforms, invalid marks, near-parallel rays, points behind a
    /// source, degenerate triangles or an invalid starting projection.
    InitialPose ComputeInitialPose(
        ImageType3D::Pointer ap, ImageType3D::Pointer lateral,
        Rigid::Pointer apToBone, Rigid::Pointer lateralToBone,
        const std::vector<PointTypeITK>& ctPoints,
        const std::vector<PointTypeITK>& apPoints,
        const std::vector<PointTypeITK>& lateralPoints) const;

    /// @brief Refine one rigid CT-to-bone pose for both views using Classic.
    ///
    /// A starting pose is required. Use ComputeInitialPose().ctToBone or an
    /// external estimate in the same bone frame. Do not pass ctToAP or ctToLateral.
    ///
    /// Classic uses coordinate search to maximize the mean intensity NCC of the
    /// AP and lateral views. It samples the detector grid at strides of 8, 4 and
    /// 2 pixels along each axis, then evaluates all unmasked pixels at full
    /// resolution without another optimization step.
    ///
    /// @warning A poor starting pose can lead to a local maximum at an adjacent
    /// vertebral level. Numerical convergence does not verify anatomical alignment.
    ///
    /// @param ct Fully buffered CT in Hounsfield units (HU), with positive finite
    /// spacing in mm and at least two voxels along each axis.
    /// @param ap Fully buffered AP radiograph; greater intensity must mean greater attenuation.
    /// @param lateral Fully buffered lateral radiograph with the same intensity convention.
    /// @param apToBone AP camera-to-bone transform, not its inverse.
    /// @param lateralToBone Lateral camera-to-bone transform in the same reference frame.
    /// @param initialCtToBone Starting CT-to-bone transform from landmarks or an external estimate.
    /// @return Result with a pose, status, per-view NCC and both full-resolution DRRs.
    /// A weak or undefined image signal is reported through Status, not an exception.
    ///
    /// @throws std::invalid_argument For invalid geometry, required DICOM attributes,
    /// transforms, incomplete buffers, mismatched mask regions or invalid ray intervals.
    Result RegisterBiplanar(
        ImageType3D::Pointer ct, ImageType3D::Pointer ap, ImageType3D::Pointer lateral,
        Rigid::Pointer apToBone, Rigid::Pointer lateralToBone,
        Rigid::Pointer initialCtToBone) const;

    /// @brief Refine the same CT-to-bone starting pose with an explicit method.
    /// @overload
    /// @param method Classic is equivalent to the six-argument overload.
    /// Hybrid uses bounded CMA-ES at detector strides of 4 and 2 pixels, then
    /// refines at full resolution by default. In automatic mode it tries L-BFGS-B
    /// and falls back to Powell if pose derivatives are unreliable or the solver
    /// fails to converge and budget remains.
    ///
    /// Hybrid maximizes the mean signed gradient correlation across both views
    /// by default. It excludes a sample if its center or any neighbor needed for
    /// the gradient is masked. Both methods return full-resolution DRRs and
    /// per-view intensity NCC, regardless of the optimization metric.
    /// @throws std::invalid_argument For an unknown method or invalid inputs.
    /// @warning Hybrid is experimental and has not been validated for clinical use.
    Result RegisterBiplanar(
        ImageType3D::Pointer ct, ImageType3D::Pointer ap, ImageType3D::Pointer lateral,
        Rigid::Pointer apToBone, Rigid::Pointer lateralToBone,
        Rigid::Pointer initialCtToBone, RefinementMethod method) const;

    /// Both stages are returned so callers can inspect the fit before and after refinement.
    struct ExampleResult
    {
        InitialPose seed;
        Result result;
    };

    /// @brief Demonstrate the full DICOM workflow without a pre-existing registration object.
    /// Uses default search settings. Pass raw segmentations, not inverted masks.
    /// @param ct Fully buffered CT volume in HU.
    /// @param ap Fully buffered AP X-ray with detector calibration metadata.
    /// @param lateral Fully buffered lateral X-ray with its own calibration metadata.
    /// @param apToBone AP camera to common bone frame.
    /// @param lateralToBone Lateral camera to the same bone frame.
    /// @param ctPoints Three CT landmarks in physical millimetres.
    /// @param apPoints Corresponding AP marks in (column, row, 0) pixels.
    /// @param lateralPoints Corresponding lateral marks in the same order.
    /// @param apSegmentation Optional AP labels to exclude with a two-pixel XY margin.
    /// @param lateralSegmentation Optional lateral labels, processed independently.
    /// @param method Defaults to Classic. Hybrid is experimental.
    /// @return Initial diagnostics and refined result. Inspect result.status before use.
    /// @throws std::invalid_argument If construction or either stage rejects the inputs.
    /// @note This example proceeds directly to refinement. Call the stages separately
    /// if you need to review the initial pose before starting the image search.
    static ExampleResult RunExample(
        ImageType3D::Pointer ct, ImageType3D::Pointer ap, ImageType3D::Pointer lateral,
        Rigid::Pointer apToBone, Rigid::Pointer lateralToBone,
        const std::vector<PointTypeITK>& ctPoints,
        const std::vector<PointTypeITK>& apPoints,
        const std::vector<PointTypeITK>& lateralPoints,
        MaskImage::Pointer apSegmentation = nullptr,
        MaskImage::Pointer lateralSegmentation = nullptr,
        RefinementMethod method = RefinementMethod::Classic);

private:
    enum class View { AP, Lateral };
    /// Validate the detector dimensions and resolve calibration for this call.
    /// The view selects the manual parameters and labels input errors.
    Intrinsics intrinsicsFor(ImageType3D::Pointer image, View view) const;

    bool manualCalibration_ = false;
    Intrinsics apK_{}, lateralK_{};
    Options options_;
};

/// Spanish alias for the same class; constructors and results are identical.
using RegistroBiplanar = BiplanarRegistration;

/// Convenience form for preparing Options before constructing the registration.
inline MaskImage::Pointer CreateRegistrationMask(
    MaskImage::Pointer segmentation, unsigned int dilationRadius = 2)
{
    return BiplanarRegistration::CreateRegistrationMask(segmentation, dilationRadius);
}
} // namespace REGISTRATION_DRR
} // namespace SPINE

#endif // SPINE_BiplanarRegistration_REGISTRATION_DRR_H
