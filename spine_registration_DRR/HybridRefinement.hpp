#ifndef SPINE_HybridRefinement_REGISTRATION_DRR_H
#define SPINE_HybridRefinement_REGISTRATION_DRR_H

#include "BiplanarRegistration.hpp"
#include <chrono>
#include <functional>

namespace SPINE
{
namespace REGISTRATION_DRR
{
/// Experimental bounded optimizer. It knows neither the detector nor the projector.
/// Each call owns its population, random generator and local solver history.
class SPINE_REGISTRATION_DRR_EXPORT HybridRefinement
{
public:
    using Clock = std::chrono::steady_clock;
    using Motion = std::array<double, 6>; // translation in mm, then XYZ angles in radians
    using Evaluator = std::function<BiplanarRegistration::Metrics(const Motion&, unsigned)>;

    struct Outcome
    {
        Motion motion;
        bool settled;
    };

    explicit HybridRefinement(const BiplanarRegistration::HybridOptions& options);

    /// The evaluator receives a physical motion from the seed and a detector stride.
    /// Pass a fresh result with seed metrics and the initial evaluation already counted.
    /// The seed rotation maps optional CT level offsets into the bone frame.
    Outcome Optimize(const Rigid& seed, const Evaluator& evaluate,
                     BiplanarRegistration::Result& result, Clock::time_point start) const;

private:
    BiplanarRegistration::HybridOptions options_;
    struct Search;
};
} // namespace REGISTRATION_DRR
} // namespace SPINE

#endif // SPINE_HybridRefinement_REGISTRATION_DRR_H
