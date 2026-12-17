#ifndef SPINE_CMAESOptimizer_REGISTRATION_DRR_H
#define SPINE_CMAESOptimizer_REGISTRATION_DRR_H
#include <array>
#include <functional>
#include <random>

namespace SPINE
{
namespace REGISTRATION_DRR
{
// One instance per registration: restarts advance the same random sequence.
class CMAESOptimizer
{
  public:
    using Parameters = std::array<double, 6>;
    using Objective = std::function<double(const Parameters &)>;
    struct Candidate
    {
        Parameters motion{};
        double score = -3; // invalid; valid similarities lie in [-1,1]
    };

    explicit CMAESOptimizer(unsigned seed) : rng(seed)
    {
    }

    // All coordinates and symmetric bounds are in scaled optimizer units.
    Candidate Maximize(Parameters mean, const Parameters &bound, unsigned generations, double sigma,
                       const Objective &evaluate);

  private:
    std::mt19937 rng;
};
} // namespace REGISTRATION_DRR
} // namespace SPINE

#endif // SPINE_CMAESOptimizer_REGISTRATION_DRR_H
