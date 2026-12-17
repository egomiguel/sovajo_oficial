#include "BiplanarRegistration.hpp"
#include "HybridRefinement.hpp"
#include <itkBinaryBallStructuringElement.h>
#include <itkBinaryDilateImageFilter.h>
#include <itkBinaryThresholdImageFilter.h>
#include <itkLandmarkBasedTransformInitializer.h>
#include <itkLinearInterpolateImageFunction.h>
#include <itkMetaDataObject.h>
#include <itkVersorRigid3DTransform.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string>

namespace SPINE
{
namespace REGISTRATION_DRR
{
namespace
{
using Registration = BiplanarRegistration;
using Point = PointTypeITK;
using Vector = itk::Vector<double, 3>;
using Transform = Rigid::Pointer;
using VersorRigid = itk::VersorRigid3DTransform<double>;
using Index = itk::ContinuousIndex<double, 3>;
using Interpolator = itk::LinearInterpolateImageFunction<ImageType3D, double>;

void require(bool valid, const char* message)
{
    if (!valid) throw std::invalid_argument(message);
}

bool finitePoint(const Point& point)
{
    return std::isfinite(point[0]) && std::isfinite(point[1]) && std::isfinite(point[2]);
}

// A rigid motion preserves lengths and angles. Unit, mutually perpendicular
// columns rule out scale and shear; a positive determinant rules out reflection.
void checkTransform(const Transform& transform)
{
    require(transform.IsNotNull(), "Missing rigid transform");
    const auto& r = transform->GetMatrix();
    for (unsigned i = 0; i < 3; ++i)
    {
        require(std::isfinite(transform->GetOffset()[i]), "Invalid transform offset");
        for (unsigned j = 0; j < 3; ++j)
        {
            double dot = 0.0;
            for (unsigned k = 0; k < 3; ++k)
                dot += r[k][i] * r[k][j];
            require(std::abs(dot - (i == j ? 1.0 : 0.0)) < 1e-6,
                    "Invalid rotation");
        }
    }
    for (unsigned i = 0; i < 3; ++i)
    {
        for (unsigned j = 0; j < 3; ++j)
            require(std::isfinite(r[i][j]), "Invalid rotation");
    }
    const double det = r[0][0]*(r[1][1]*r[2][2]-r[1][2]*r[2][1])
                     - r[0][1]*(r[1][0]*r[2][2]-r[1][2]*r[2][0])
                     + r[0][2]*(r[1][0]*r[2][1]-r[1][1]*r[2][0]);
    require(det > 0, "Reflected camera frame");
}

Transform inverse(const Transform& transform)
{
    Transform result = VersorRigid::New().GetPointer();
    require(transform->GetInverse(result.GetPointer()), "Noninvertible transform");
    return result;
}

// Apply inner first. ITK's offset includes the effect of the rotation centre:
// outer(inner(p)) = R_outer * R_inner * p + R_outer * offset_inner + offset_outer.
Transform compose(const Transform& outer, const Transform& inner)
{
    Transform result = VersorRigid::New().GetPointer();
    result->SetMatrix(outer->GetMatrix() * inner->GetMatrix());
    result->SetOffset(outer->TransformVector(inner->GetOffset()) + outer->GetOffset());
    return result;
}

template<class T>
void checkBuffer(const itk::SmartPointer<T>& image)
{
    require(image.IsNotNull() && image->GetBufferPointer() &&
            image->GetBufferedRegion() == image->GetLargestPossibleRegion(),
            "Expected a fully buffered image");
}

// Keep both directions of the same extrinsic transform: rays travel from
// camera to bone, while reprojection takes bone points back to the camera.
struct Camera
{
    ImageType3D::Pointer image;
    Registration::Intrinsics k;
    Transform toBone, fromBone;
    ImageType3D::SizeType size;
    MaskImage::Pointer mask;

    Camera(ImageType3D::Pointer xray, Registration::Intrinsics calibration,
           Transform extrinsic, MaskImage::Pointer roi = nullptr)
        : image(xray), k(calibration), toBone(extrinsic), mask(roi)
    {
        checkTransform(toBone);
        fromBone = inverse(toBone);
        size = image->GetLargestPossibleRegion().GetSize();
        if (mask)
        {
            checkBuffer(mask);
            require(mask->GetLargestPossibleRegion() == image->GetLargestPossibleRegion(),
                    "Mask and X-ray regions differ");
        }
    }

    // Undo the pixel projection at unit depth. Normalization makes distance
    // along this vector a physical length once expressed in a metric frame.
    Vector ray(double x, double y) const
    {
        Vector direction;
        direction[0] = (x - k.cx) / k.fx;
        direction[1] = (y - k.cy) / k.fy;
        direction[2] = 1;
        direction.Normalize();
        return direction;
    }

    Vector landmarkRay(const Point& pixel) const
    {
        require(finitePoint(pixel) && pixel[2] == 0 && pixel[0] >= 0 && pixel[1] >= 0 &&
                pixel[0] <= size[0]-1 && pixel[1] <= size[1]-1, "Invalid X-ray landmark");
        return toBone->TransformVector(ray(pixel[0], pixel[1]));
    }

    double meanSquare(const Transform& ctToBone, const std::vector<Point>& points,
                      const std::vector<Point>& pixels) const
    {
        double sum = 0;
        for (unsigned i = 0; i < 3; ++i)
        {
            const auto p = fromBone->TransformPoint(ctToBone->TransformPoint(points[i]));
            if (!finitePoint(p) || p[2] <= 0) return std::numeric_limits<double>::infinity();
            const double dx = k.fx*p[0]/p[2] + k.cx - pixels[i][0];
            const double dy = k.fy*p[1]/p[2] + k.cy - pixels[i][1];
            sum += dx*dx + dy*dy;
        }
        return sum / 3;
    }
};

Point triangulate(const Camera& ap, const Camera& lat, const Point& a, const Point& b,
                  double& gap)
{
    const Vector u = ap.landmarkRay(a), v = lat.landmarkRay(b);
    const Point origin(0.0);
    const auto sourceA = ap.toBone->TransformPoint(origin);
    const auto sourceB = lat.toBone->TransformPoint(origin);
    const Vector baseline = sourceA - sourceB;
    // Minimize the squared distance between sourceA + ta*u and sourceB + tb*v.
    // The shortest connecting segment is perpendicular to both unit directions.
    // The denominator is sin(angle)^2: nearly parallel rays make depth unstable.
    const double uv = u*v, denominator = 1 - uv*uv;
    require(baseline.GetNorm() > 1e-6 && denominator > 1e-4, "Unstable triangulation");
    const double ta = (uv*(v*baseline) - u*baseline) / denominator;
    const double tb = (v*baseline - uv*(u*baseline)) / denominator;
    require(ta > 0 && tb > 0, "Landmark behind source");
    const Point pa = sourceA + u*ta, pb = sourceB + v*tb;
    // Noisy marks rarely give an exact intersection. Use the midpoint so
    // neither view is preferred, and report the separation before fitting.
    gap = pa.EuclideanDistanceTo(pb);
    return pa + (pb-pa)*0.5;
}

void checkTriangle(const std::vector<Point>& points)
{
    const Vector a = points[1]-points[0], b = points[2]-points[0];
    const double longest = std::max({a.GetNorm(), b.GetNorm(), (a-b).GetNorm()});
    // The cross-product norm is twice the triangle area. Scaling the threshold
    // by the longest edge squared makes the collinearity check independent of size.
    Vector cross;
    cross[0] = a[1] * b[2] - a[2] * b[1];
    cross[1] = a[2] * b[0] - a[0] * b[2];
    cross[2] = a[0] * b[1] - a[1] * b[0];
    require(longest > 1e-6 && cross.GetNorm() > 1e-3*longest*longest,
            "Degenerate landmark triangle");
}

// Rotate about the transformed CT pivot, independent of the input transform center.
Transform perturb(const Transform& pose, const Point& pivot, unsigned axis, double step)
{
    Transform delta = VersorRigid::New().GetPointer();
    Vector direction(0.0);
    direction[axis % 3] = 1;
    if (axis < 3)
        delta->SetTranslation(direction*step);
    else
    {
        itk::Versor<double> rotation;
        rotation.Set(direction, step);
        delta->SetCenter(pose->TransformPoint(pivot));
        delta->SetMatrix(rotation.GetMatrix());
    }
    return compose(delta, pose);
}

// Coordinate ascent shared by both stages. Compare both signs from the same
// starting pose for each axis. Only halve the step after a full sweep without
// improvement. The return value indicates small steps, not registration accuracy.
template<class Score>
bool optimize(Transform& pose, const Point& pivot, double mm, double radians,
              unsigned sweeps, double minScale, const Score& score)
{
    double best = score(pose);
    double scale = 1;
    for (unsigned sweep = 0; sweep < sweeps; ++sweep)
    {
        bool improved = false;
        for (unsigned axis = 0; axis < 6; ++axis)
        {
            const auto start = pose;
            const double step = scale * (axis < 3 ? mm : radians);
            for (double sign : {-1.0, 1.0})
            {
                auto trial = perturb(start, pivot, axis, sign*step);
                const double value = score(trial);
                if (value > best + 1e-12)
                {
                    best = value;
                    pose = trial;
                    improved = true;
                }
            }
        }
        if (!improved) scale *= 0.5;
        if (scale < minScale) return true;
    }
    return false;
}

void setPose(Registration::Pose& output, const Transform& pose,
             const Camera& ap, const Camera& lat)
{
    output.ctToBone = pose;
    output.ctToAP = compose(ap.fromBone, pose);
    output.ctToLateral = compose(lat.fromBone, pose);
}
} // namespace

MaskImage::Pointer BiplanarRegistration::CreateRegistrationMask(
    MaskImage::Pointer segmentation, unsigned int dilationRadius)
{
    if (segmentation.IsNull()) return nullptr;

    using Threshold = itk::BinaryThresholdImageFilter<MaskImage, MaskImage>;
    auto binary = Threshold::New();
    binary->SetInput(segmentation);
    binary->SetLowerThreshold(1);
    binary->SetUpperThreshold(255);
    binary->SetInsideValue(1);
    binary->SetOutsideValue(0);

    using Kernel = itk::BinaryBallStructuringElement<MaskImage::PixelType, 3>;
    Kernel::RadiusType radius = {{dilationRadius, dilationRadius, 0}};
    Kernel kernel;
    kernel.SetRadius(radius);
    kernel.CreateStructuringElement();

    using Dilate = itk::BinaryDilateImageFilter<MaskImage, MaskImage, Kernel>;
    auto dilate = Dilate::New();
    dilate->SetInput(binary->GetOutput());
    dilate->SetKernel(kernel);
    dilate->SetDilateValue(1);

    // NCC includes nonzero pixels, so keep only the remaining background.
    auto invert = Threshold::New();
    invert->SetInput(dilate->GetOutput());
    invert->SetLowerThreshold(0);
    invert->SetUpperThreshold(0);
    invert->SetInsideValue(1);
    invert->SetOutsideValue(0);
    invert->Update();
    MaskImage::Pointer mask = invert->GetOutput();
    mask->DisconnectPipeline();
    return mask;
}

BiplanarRegistration::BiplanarRegistration(const Options& options) : options_(options)
{
    for (double step : {options.translationMm, options.rotationRad, options.rayStepMm})
        require(std::isfinite(step) && step > 0, "Invalid step size");
    require(options.sweepsPerLevel > 0, "Invalid iteration limit");
}

BiplanarRegistration::BiplanarRegistration(Intrinsics ap, Intrinsics lateral)
    : BiplanarRegistration(ap, lateral, Options{}) {}

BiplanarRegistration::BiplanarRegistration(Intrinsics ap, Intrinsics lateral, const Options& options)
    : BiplanarRegistration(options)
{
    const auto valid = [](const Intrinsics& k) {
        return std::isfinite(k.fx) && std::isfinite(k.fy) && k.fx > 0 && k.fy > 0 &&
               std::isfinite(k.cx) && std::isfinite(k.cy);
    };
    require(valid(ap), "AP X-ray: invalid manual intrinsics");
    require(valid(lateral), "Lateral X-ray: invalid manual intrinsics");
    apK_ = ap;
    lateralK_ = lateral;
    manualCalibration_ = true;
}

BiplanarRegistration::Intrinsics BiplanarRegistration::intrinsicsFor(
    ImageType3D::Pointer image, View view) const
{
    const std::string prefix = view == View::AP ? "AP X-ray: " : "Lateral X-ray: ";
    if (!image) throw std::invalid_argument(prefix + "null image");
    const auto size = image->GetLargestPossibleRegion().GetSize();
    if (!size[0] || !size[1] || size[2] != 1)
        throw std::invalid_argument(prefix + "invalid dimensions; expected nonzero width and height and depth one");
    if (manualCalibration_) return view == View::AP ? apK_ : lateralK_;

    const auto& dictionary = image->GetMetaDataDictionary();
    const auto read = [&](const char* tag, const char* name) {
        std::string value;
        if (!itk::ExposeMetaData<std::string>(dictionary, tag, value))
            throw std::invalid_argument(prefix + "missing or unreadable " + name);
        return value;
    };
    const auto positive = [&](const std::string& value, const char* name) {
        std::istringstream input(value);
        input.imbue(std::locale::classic());
        double number;
        if (value.find_first_not_of(" 0123456789.+-eE") != std::string::npos ||
            !(input >> number) || !(input >> std::ws).eof() ||
            !std::isfinite(number) || number <= 0)
            throw std::invalid_argument(prefix + "invalid " + name);
        return number;
    };
    const char* distance = "DistanceSourceToDetector (0018|1110)";
    const char* spacing = "ImagerPixelSpacing (0018|1164)";
    const double sdd = positive(read("0018|1110", distance), distance);
    const auto pair = read("0018|1164", spacing);
    const auto separator = pair.find('\\');
    if (separator == std::string::npos || separator != pair.rfind('\\'))
        throw std::invalid_argument(prefix + "expected row and column values in " + spacing);
    // DICOM stores row spacing first, then column spacing.
    const double spacingY = positive(pair.substr(0, separator), spacing);
    const double spacingX = positive(pair.substr(separator + 1), spacing);
    const double fx = sdd / spacingX, fy = sdd / spacingY;
    if (!std::isfinite(fx) || !std::isfinite(fy) || fx <= 0 || fy <= 0)
        throw std::invalid_argument(prefix + "invalid focal length from " + distance + " and " + spacing);
    return {fx, fy, (size[0] - 1) / 2.0, (size[1] - 1) / 2.0};
}

BiplanarRegistration::InitialPose BiplanarRegistration::ComputeInitialPose(
    ImageType3D::Pointer ap, ImageType3D::Pointer lateral,
    Rigid::Pointer apToBone, Rigid::Pointer lateralToBone,
    const std::vector<PointTypeITK>& ctPoints, const std::vector<PointTypeITK>& apPoints,
    const std::vector<PointTypeITK>& lateralPoints) const
{
    require(ctPoints.size() == 3 && apPoints.size() == 3 && lateralPoints.size() == 3,
            "Expected three corresponding landmarks per input");
    const Camera front(ap, intrinsicsFor(ap, View::AP), apToBone);
    const Camera side(lateral, intrinsicsFor(lateral, View::Lateral), lateralToBone);
    InitialPose result;
    std::vector<Point> bonePoints;
    for (unsigned i = 0; i < 3; ++i)
    {
        require(finitePoint(ctPoints[i]), "Invalid CT landmark");
        bonePoints.push_back(triangulate(front, side, apPoints[i], lateralPoints[i],
                                         result.rayGapMm[i]));
    }
    checkTriangle(ctPoints);
    checkTriangle(bonePoints);

    // ITK dispatches the rigid landmark fit through the Versor subclass.
    using Initializer = itk::LandmarkBasedTransformInitializer<VersorRigid, ImageType3D, ImageType3D>;
    auto fitted = VersorRigid::New();
    auto initializer = Initializer::New();
    initializer->SetTransform(fitted);
    initializer->SetFixedLandmarks(ctPoints);
    initializer->SetMovingLandmarks(bonePoints);
    initializer->InitializeTransform();
    Transform pose = fitted.GetPointer();
    const Point pivot = pose->GetCenter();
    const auto score = [&](const Transform& candidate) {
        // The optimizer maximizes scores, so negate both squared pixel errors.
        return -front.meanSquare(candidate, ctPoints, apPoints)
               -side.meanSquare(candidate, ctPoints, lateralPoints);
    };
    require(std::isfinite(score(pose)), "Invalid initial projection");
    optimize(pose, pivot, 1, 0.01, 100, 1.0/1024, score);
    setPose(result, pose, front, side);
    result.rmsPixels = {std::sqrt(front.meanSquare(pose, ctPoints, apPoints)),
                        std::sqrt(side.meanSquare(pose, ctPoints, lateralPoints))};
    return result;
}

namespace
{
// Integrate in mm. Continuous indices account for the CT direction and start index.
class Projector
{
public:
    Projector(ImageType3D::Pointer ct, double step) : step_(step)
    {
        interpolation_ = Interpolator::New();
        interpolation_->SetInputImage(ct);
        const auto region = ct->GetLargestPossibleRegion();
        for (unsigned i = 0; i < 3; ++i)
        {
            low_[i] = region.GetIndex()[i] - 0.5;
            high_[i] = low_[i] + region.GetSize()[i];
        }
    }

    double integrate(const Index& source, const Vector& direction) const
    {
        // Intersect the forward ray with each axis-aligned slab in continuous
        // index space. The overlapping distance interval is inside the CT (in mm).
        double enter = 0, exit = std::numeric_limits<double>::infinity();
        for (unsigned i = 0; i < 3; ++i)
        {
            if (std::abs(direction[i]) < 1e-14)
            {
                if (source[i] < low_[i] || source[i] >= high_[i]) return 0;
                continue;
            }
            double a = (low_[i]-source[i])/direction[i];
            double b = (high_[i]-source[i])/direction[i];
            if (a > b) std::swap(a,b);
            enter = std::max(enter,a);
            exit = std::min(exit,b);
        }
        if (exit <= enter) return 0;
        // Split the clipped segment evenly and sample each subinterval at its
        // midpoint. The actual step never exceeds the requested spacing.
        const double count = std::ceil((exit-enter)/step_);
        require(count >= 1 && count <= 1e6, "Invalid integration interval");
        const double delta = (exit-enter)/count;
        double sum = 0;
        for (unsigned j = 0; j < static_cast<unsigned>(count); ++j)
        {
            const double distance = enter + (j+0.5)*delta;
            Index index;
            for (unsigned i = 0; i < 3; ++i)
                index[i] = source[i] + distance*direction[i];
            if (interpolation_->IsInsideBuffer(index))
            {
                const double hu = interpolation_->EvaluateAtContinuousIndex(index);
                // Approximate attenuation relative to water: -1000 HU gives zero,
                // 0 HU gives one. Multiplying the sum by delta integrates over mm.
                sum += std::max(0.0, 1 + hu/1000);
            }
        }
        return sum*delta;
    }

private:
    double step_;
    Index low_, high_;
    Interpolator::Pointer interpolation_;
};

DRRImage::Pointer allocateDRR(ImageType3D::Pointer image)
{
    auto result = DRRImage::New();
    result->CopyInformation(image);
    result->SetRegions(image->GetLargestPossibleRegion());
    result->Allocate();
    return result;
}

struct Moments
{
    double n=0, x=0, y=0, xx=0, yy=0, xy=0;
    void add(double a, double b)
    {
        double dx=a-x, dy=b-y;
        x+=dx/++n;
        y+=dy/n;
        xx+=dx*(a-x);
        yy+=dy*(b-y);
        xy+=dx*(b-y);
    }
    double value() const
    {
        if (n<16 || !(xx>1e-12 && yy>1e-12)) return -2;
        double r=xy/std::sqrt(xx*yy);
        return std::isfinite(r) ? std::max(-1.,std::min(1.,r)) : -2;
    }
};

double correlate(const Camera& camera, const Transform& boneToCT,
                 const ImageType3D::Pointer& ct, const Projector& projector,
                 unsigned stride, DRRImage::Pointer output = nullptr, bool renderOnly = false)
{
    const auto cameraToCT = compose(boneToCT, camera.toBone);
    Index source;
    // The source can lie outside the CT; the projector clips the ray.
    ct->TransformPhysicalPointToContinuousIndex(cameraToCT->TransformPoint(Point(0.0)), source);
    const auto* observed = camera.image->GetBufferPointer();
    const auto* mask = camera.mask ? camera.mask->GetBufferPointer() : nullptr;
    const auto width = camera.size[0];
    Moments correlation;
    for (std::size_t row = stride/2; row < camera.size[1]; row += stride)
    {
        for (std::size_t col = stride/2; col < width; col += stride)
        {
            const auto offset = row*width + col;
            const bool include = !mask || mask[offset];
            // Skip excluded rays during search. For final DRRs, still render these
            // pixels but leave them out of the correlation statistics.
            if (!include && !output) continue;
            const Vector physical = cameraToCT->TransformVector(camera.ray(col,row));
            Vector direction;
            // Rotate into grid axes, then convert mm to voxels per mm. Do not
            // normalize again: the integration parameter must stay in mm.
            ct->TransformPhysicalVectorToLocalVector(physical,direction);
            for (unsigned i = 0; i < 3; ++i) direction[i] /= ct->GetSpacing()[i];
            const double x = projector.integrate(source,direction);
            if (output) output->GetBufferPointer()[offset] = static_cast<float>(x);
            if (include && !renderOnly) correlation.add(x, observed[offset]);
        }
    }
    return correlation.value();
}

using Clock = HybridRefinement::Clock;
using Metrics = Registration::Metrics;

// Direct detector sampling: no smoothing, image interpolation or zero-filled edges.
// Pearson on intensities and on each central difference over the SAME valid crosses.
// Signed GC = (rho(dx)+rho(dy))/2; equal AP/lateral weights, no polarity flip.
void measure(const Camera& c, DRRImage::Pointer drr, unsigned s, Metrics& m, unsigned view)
{
    const auto w=c.size[0], h=c.size[1];
    const auto* mask=c.mask ? c.mask->GetBufferPointer() : nullptr;
    const auto* a=c.image->GetBufferPointer();
    const auto* b=drr->GetBufferPointer();
    Moments intensity, gx, gy;
    const size_t dy=w*s;
    for (size_t y=s/2+s; y+s<h; y+=s)
        for (size_t x=s/2+s; x+s<w; x+=s)
        {
            const size_t i=y*w+x;
            if (mask && !(mask[i] && mask[i-s] && mask[i+s] && mask[i-dy] && mask[i+dy])) continue;
            intensity.add(a[i],b[i]);
            gx.add(a[i+s]-a[i-s],b[i+s]-b[i-s]);
            gy.add(a[i+dy]-a[i-dy],b[i+dy]-b[i-dy]);
        }
    m.coverage[view]=intensity.n/(double(w)*h);
    m.intensity[view]=intensity.value();
    if (gx.value()>=-1 && gy.value()>=-1) m.gradient[view]=(gx.value()+gy.value())/2;
}
} // namespace

BiplanarRegistration::Result BiplanarRegistration::RegisterBiplanar(
    ImageType3D::Pointer ct, ImageType3D::Pointer ap, ImageType3D::Pointer lateral,
    Rigid::Pointer apToBone, Rigid::Pointer lateralToBone, Rigid::Pointer initialCtToBone) const
{
    return RegisterBiplanar(ct,ap,lateral,apToBone,lateralToBone,initialCtToBone,RefinementMethod::Classic);
}

BiplanarRegistration::Result BiplanarRegistration::RegisterBiplanar(
    ImageType3D::Pointer ct, ImageType3D::Pointer ap, ImageType3D::Pointer lateral,
    Rigid::Pointer apToBone, Rigid::Pointer lateralToBone, Rigid::Pointer initialCtToBone,
    RefinementMethod method) const
{
    const auto start=Clock::now();
    require(method==RefinementMethod::Classic || method==RefinementMethod::Hybrid,"Invalid refinement method");
    const auto apK = intrinsicsFor(ap, View::AP);
    const auto lateralK = intrinsicsFor(lateral, View::Lateral);
    checkBuffer(ct);
    checkBuffer(ap);
    checkBuffer(lateral);
    checkTransform(initialCtToBone);
    const Camera front(ap, apK, apToBone, options_.apMask);
    const Camera side(lateral, lateralK, lateralToBone, options_.lateralMask);
    const auto region = ct->GetLargestPossibleRegion();
    Index center;
    for (unsigned i = 0; i < 3; ++i)
    {
        require(region.GetSize()[i] > 1 && std::isfinite(ct->GetSpacing()[i]) &&
                ct->GetSpacing()[i] > 0, "Invalid CT geometry");
        center[i] = region.GetIndex()[i] + 0.5*(region.GetSize()[i]-1);
    }
    Point pivot;
    ct->TransformContinuousIndexToPhysicalPoint(center, pivot);
    require(finitePoint(pivot), "Invalid CT center");
    const Projector projector(ct,options_.rayStepMm);
    // Keep the output independent of the caller even when no step improves the seed.
    Transform pose = VersorRigid::New().GetPointer();
    pose->SetMatrix(initialCtToBone->GetMatrix());
    pose->SetOffset(initialCtToBone->GetOffset());
    Result result;
    result.drrAP=allocateDRR(ap);
    result.drrLateral=allocateDRR(lateral);
    if (method==RefinementMethod::Hybrid)
    {
        require((apToBone->GetOffset()-lateralToBone->GetOffset()).GetNorm()>1e-6,
                "Hybrid: coincident camera sources");
        for (const Camera* c:{&front,&side})
        {
            require(finitePoint(c->image->GetOrigin()),"Invalid detector origin");
            for (unsigned i=0;i<3;++i)
            {
                require(std::isfinite(c->image->GetSpacing()[i]) && c->image->GetSpacing()[i]>0,
                        "Invalid detector spacing");
                for (unsigned j=0;j<3;++j)
                    require(std::isfinite(c->image->GetDirection()[i][j]),"Invalid detector direction");
            }
            require(c->mask || !options_.hybrid.requireMasks,c==&front?"AP mask required":"Lateral mask required");
            if (c->mask)
                require(c->mask->GetOrigin()==c->image->GetOrigin() &&
                        c->mask->GetSpacing()==c->image->GetSpacing() &&
                        c->mask->GetDirection()==c->image->GetDirection(),
                        c==&front?"AP mask geometry mismatch":"Lateral mask geometry mismatch");
        }
    }
    const auto initialInverse=inverse(pose);
    const auto renderMetrics = [&](const Transform& inv, unsigned stride) {
        correlate(front, inv, ct, projector, stride, result.drrAP, true);
        correlate(side, inv, ct, projector, stride, result.drrLateral, true);
        Metrics metrics;
        measure(front, result.drrAP, stride, metrics, 0);
        measure(side, result.drrLateral, stride, metrics, 1);
        return metrics;
    };
    result.initial = renderMetrics(initialInverse, 1);
    result.evaluations=1;
    bool settled = false, valid = false;
    if (method==RefinementMethod::Hybrid)
    {
        const auto applyMotion = [pose, pivot](const HybridRefinement::Motion& motion) {
            auto candidate = pose;
            for (unsigned axis = 0; axis < motion.size(); ++axis)
                if (motion[axis] != 0)
                    candidate = perturb(candidate, pivot, axis, motion[axis]);
            return candidate;
        };
        const auto evaluate = [&](const HybridRefinement::Motion& motion, unsigned stride) {
            return renderMetrics(inverse(applyMotion(motion)), stride);
        };
        const HybridRefinement optimizer(options_.hybrid);
        const auto outcome = optimizer.Optimize(*pose, evaluate, result, start);
        settled = outcome.settled;
        pose = applyMotion(outcome.motion);
        valid=true;
    }
    else
    // Subsample detector pixels, not the CT volume. Carry the best pose into
    // each finer grid and reduce the initial motion steps proportionally.
    for (unsigned stride : {8u,4u,2u})
    {
        const auto score = [&](const Transform& candidate) {
            ++result.evaluations;
            const auto boneToCT = inverse(candidate);
            const double a = correlate(front,boneToCT,ct,projector,stride);
            const double b = correlate(side,boneToCT,ct,projector,stride);
            // An unavailable view invalidates the pair. Keep this score below
            // all valid averages, which lie between -1 and +1.
            return a < -1 || b < -1 ? -3.0 : (a+b)/2;
        };
        const double factor = stride/8.0;
        settled = optimize(pose, pivot, options_.translationMm*factor,
                           options_.rotationRad*factor, options_.sweepsPerLevel, 0.125, score);
        valid = score(pose) >= -1;
    }
    setPose(result,pose,front,side);
    const auto boneToCT = inverse(pose);
    // Evaluate the final pose at full resolution without another optimization.
    // The stopping flag describes only the last search level (stride 2).
    result.ncc = {correlate(front,boneToCT,ct,projector,1,result.drrAP),
                  correlate(side,boneToCT,ct,projector,1,result.drrLateral)};
    ++result.evaluations;
    result.projections=2*result.evaluations;
    measure(front,result.drrAP,1,result.finalMetrics,0);
    measure(side,result.drrLateral,1,result.finalMetrics,1);
    if (method==RefinementMethod::Hybrid)
    {
        const auto& scores=options_.hybrid.intensityObjective?result.finalMetrics.intensity:result.finalMetrics.gradient;
        valid=scores[0]>=-1 && scores[1]>=-1;
        if (scores[0]<-1) result.diagnostic+="AP insufficient support/variance; ";
        if (scores[1]<-1) result.diagnostic+="lateral insufficient support/variance; ";
        if (options_.hybrid.seconds>0 &&
            std::chrono::duration<double>(Clock::now()-start).count()>=options_.hybrid.seconds &&
            !result.budgetReached)
        {
            result.budgetReached=true;
            settled=false;
            result.diagnostic+="time budget during final rendering; ";
        }
    }
    else
    {
        result.budgetReached=!settled;
        if (!valid || result.ncc[0]<-1 || result.ncc[1]<-1)
            result.diagnostic="insufficient signal";
        else if (!settled) result.diagnostic="sweep budget";
    }
    if (valid && result.ncc[0] >= -1 && result.ncc[1] >= -1)
        result.status = settled ? Status::Candidate : Status::SearchBudgetReached;
    if (result.status==Status::SearchBudgetReached && !result.budgetReached)
        result.status=Status::LocalFailure;
    return result;
}

BiplanarRegistration::ExampleResult BiplanarRegistration::RunExample(
    ImageType3D::Pointer ct, ImageType3D::Pointer ap, ImageType3D::Pointer lateral,
    Rigid::Pointer apToBone, Rigid::Pointer lateralToBone,
    const std::vector<PointTypeITK>& ctPoints,
    const std::vector<PointTypeITK>& apPoints,
    const std::vector<PointTypeITK>& lateralPoints,
    MaskImage::Pointer apSegmentation, MaskImage::Pointer lateralSegmentation,
    RefinementMethod method)
{
    // Convert each segmentation once. A missing mask keeps the entire view.
    Options options;
    options.apMask = CreateRegistrationMask(apSegmentation);
    options.lateralMask = CreateRegistrationMask(lateralSegmentation);

    // Read calibration from each X-ray's DICOM tags.
    const BiplanarRegistration registration(options);

    // Match the three anatomical landmarks to estimate the starting alignment.
    ExampleResult example;
    example.seed = registration.ComputeInitialPose(
        ap, lateral, apToBone, lateralToBone, ctPoints, apPoints, lateralPoints);

    // Refine directly in the shared bone frame.
    example.result = registration.RegisterBiplanar(
        ct, ap, lateral, apToBone, lateralToBone, example.seed.ctToBone, method);
    return example;
}

} // namespace REGISTRATION_DRR
} // namespace SPINE
