#include "CMAESOptimizer.hpp"
#include <vnl/algo/vnl_symmetric_eigensystem.h>
#include <algorithm>
#include <cmath>
#include <numeric>

namespace SPINE
{
namespace REGISTRATION_DRR
{
namespace
{
using Params = CMAESOptimizer::Parameters;

bool inside(const Params &x, const Params &bound)
{
    for (unsigned i = 0; i < x.size(); ++i)
        if (!(std::abs(x[i]) <= bound[i])) return false;
    return true;
}
} // namespace

// Positive-weight (4,9) CMA-ES with rank-one and rank-mu adaptation.
CMAESOptimizer::Candidate CMAESOptimizer::Maximize(Parameters mean, const Parameters &bound,
                                                   unsigned generations, double sigma,
                                                   const Objective &evaluate)
{
    Candidate winner;
    Params pc{}, ps{}; // covariance and step-size evolution paths
    vnl_matrix<double> C(6, 6, 0.);
    C.set_identity();
    double weights[4], sum = 0, squares = 0;
    for (int i = 0; i < 4; ++i)
        sum += (weights[i] = std::log(4.5 / (i + 1)));
    for (double &w : weights)
    {
        w /= sum;
        squares += w * w;
    }
    const double mu = 1 / squares, cs = (mu + 2) / (mu + 11), cc = (4 + mu / 6) / (10 + mu / 3);
    const double c1 = 2 / (7.3 * 7.3 + mu), cm = std::min(1 - c1, 2 * (mu - 2 + 1 / mu) / (64 + mu));
    const double chi = std::sqrt(6.) * (1 - 1. / 24 + 1. / 756);
    std::normal_distribution<double> normal;
    for (unsigned g = 0; g < generations; ++g)
    {
        vnl_symmetric_eigensystem<double> eig(C);
        struct Draw
        {
            Params x;
            double f;
        };
        std::array<Draw, 9> pop;
        // Reject out-of-box draws before clipping the last attempt.
        for (auto &d : pop)
        {
            for (int attempt = 0; attempt < 32; ++attempt)
            {
                d.x = mean;
                for (int j = 0; j < 6; ++j)
                {
                    double z = sigma * std::sqrt(std::max(1e-14, eig.get_eigenvalue(j))) * normal(rng);
                    for (int i = 0; i < 6; ++i)
                        d.x[i] += eig.V(i, j) * z;
                }
                if (inside(d.x, bound)) break;
            }
            for (int i = 0; i < 6; ++i)
                d.x[i] = std::max(-bound[i], std::min(bound[i], d.x[i]));
            d.f = evaluate(d.x);
        }
        std::stable_sort(pop.begin(), pop.end(), [](const Draw &l, const Draw &r) { return l.f > r.f; });
        if (pop[0].f < -1) continue;
        if (pop[0].f > winner.score) winner = {pop[0].x, pop[0].f};
        Params y{}, white{}, steps[4]{};
        for (int k = 0; k < 4; ++k)
        {
            for (int i = 0; i < 6; ++i)
                steps[k][i] = (pop[k].x[i] - mean[i]) / sigma;
            for (int i = 0; i < 6; ++i)
                y[i] += weights[k] * steps[k][i];
        }
        for (int i = 0; i < 6; ++i)
            mean[i] += sigma * y[i];
        // Whiten the weighted displacement using the covariance eigenbasis.
        for (int j = 0; j < 6; ++j)
        {
            double z = 0;
            for (int i = 0; i < 6; ++i)
                z += eig.V(i, j) * y[i];
            z /= std::sqrt(std::max(1e-14, eig.get_eigenvalue(j)));
            for (int i = 0; i < 6; ++i)
                white[i] += eig.V(i, j) * z;
        }
        // Update both evolution paths, covariance and global step size.
        for (int i = 0; i < 6; ++i)
            ps[i] = (1 - cs) * ps[i] + std::sqrt(cs * (2 - cs) * mu) * white[i];
        double norm = std::sqrt(std::inner_product(ps.begin(), ps.end(), ps.begin(), 0.));
        bool h = norm / std::sqrt(1 - std::pow(1 - cs, 2. * (g + 1))) < (1.4 + 2. / 7) * chi;
        for (int i = 0; i < 6; ++i)
            pc[i] = (1 - cc) * pc[i] + (h ? std::sqrt(cc * (2 - cc) * mu) * y[i] : 0);
        for (int i = 0; i < 6; ++i)
            for (int j = 0; j < 6; ++j)
            {
                C(i, j) = (1 - c1 - cm + (h ? 0 : c1 * cc * (2 - cc))) * C(i, j) + c1 * pc[i] * pc[j];
                for (int k = 0; k < 4; ++k)
                    C(i, j) += cm * weights[k] * steps[k][i] * steps[k][j];
            }
        sigma = std::max(1e-8, std::min(10., sigma * std::exp(cs / (1 + cs) * (norm / chi - 1))));
    }
    return winner;
}
} // namespace REGISTRATION_DRR
} // namespace SPINE
