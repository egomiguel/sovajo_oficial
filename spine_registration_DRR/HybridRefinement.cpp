#include "HybridRefinement.hpp"
#include <itkLBFGSBOptimizer.h>
#include <itkPowellOptimizer.h>
#include <itkSingleValuedCostFunction.h>
#include "CMAESOptimizer.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace SPINE
{
namespace REGISTRATION_DRR
{
namespace
{
using Registration = BiplanarRegistration;
using Metrics = Registration::Metrics;
using Params = HybridRefinement::Motion;
using Local = Registration::LocalMethod;

void require(bool valid, const char *message)
{
    if (!valid) throw std::invalid_argument(message);
}

double dot(const Params &x, const Params &y)
{
    return std::inner_product(x.begin(), x.end(), y.begin(), 0.);
}
Params plus(Params a, const Params &b, double scale)
{
    for (int i = 0; i < 6; ++i)
        a[i] += scale * b[i];
    return a;
}
struct StopSearch
{
};
} // namespace

struct HybridRefinement::Search
{
    const Registration::HybridOptions &cfg;
    Registration::Result &out;
    const Rigid &seed;
    const Evaluator &evaluate;
    Clock::time_point start;
    Params bound{}, best{};
    double bestScore = -3;
    unsigned stride = 1;
    unsigned reserve = 1; // final full-resolution DRRs
    using Candidate = CMAESOptimizer::Candidate;
    Candidate fullBest;
    std::vector<Candidate> ranked;
    Clock::time_point fineStart;
    unsigned fineBegin = 0;
    std::vector<Params> finalists;

    Motion physicalMotion(Params x) const
    {
        for (unsigned j = 0; j < 6; ++j)
            x[j] *= j < 3 ? cfg.scaleMm : cfg.scaleRad;
        return x;
    }

    double score(const Metrics &m) const
    {
        const auto &v = cfg.intensityObjective ? m.intensity : m.gradient;
        return v[0] < -1 || v[1] < -1 ? -3 : (v[0] + v[1]) / 2;
    }
    bool inside(const Params &x) const
    {
        for (int i = 0; i < 6; ++i)
            if (!(std::abs(x[i]) <= bound[i])) return false;
        return true;
    }
    double eval(const Params &x)
    {
        if (!inside(x)) return -4;
        if (out.evaluations + reserve >= cfg.evaluations ||
            (cfg.seconds > 0 && std::chrono::duration<double>(Clock::now() - start).count() >= cfg.seconds))
            throw StopSearch{};
        ++out.evaluations;
        const double f = score(evaluate(physicalMotion(x), stride));
        if (f > bestScore)
        {
            bestScore = f;
            best = x;
        }
        return f;
    }

    // Finite differences of negative similarity w.r.t. scaled POSE coordinates.
    bool derivative(const Params &x, const Params &d, double h, double &value)
    {
        double l = eval(plus(x, d, -h)), r = eval(plus(x, d, h));
        if (l < -1 || r < -1) return false;
        value = (l - r) / (2 * h);
        return std::isfinite(value);
    }
    bool gradient(const Params &x, Params &grad)
    {
        for (int i = 0; i < 6; ++i)
        {
            Params axis{};
            axis[i] = 1;
            if (!derivative(x, axis, 0.002, grad[i])) return false;
        }
        return true;
    }
    bool reliable(const Params &x, const Params &grad)
    {
        for (Params d : {Params{{.5, -.5, .5, 0, .5, 0}}, Params{{0, .5, 0, .5, -.5, .5}}})
            for (double h : {0.001, 0.004})
            {
                double v;
                if (!derivative(x, d, h, v) ||
                    std::abs(v - dot(d, grad)) > 1e-4 + 0.1 * std::max(std::abs(v), std::abs(dot(d, grad))))
                    return false;
            }
        return true;
    }
    struct UnreliableDerivative
    {
    };

    // Both ITK optimizers minimize the negative similarity in scaled coordinates.
    // Powell has no box API: eval rejects out-of-bounds points before projecting.
    class Cost final : public itk::SingleValuedCostFunction
    {
      public:
        using Self = Cost;
        using Pointer = itk::SmartPointer<Self>;
        itkNewMacro(Self);
        Search *search = nullptr; // non-owning; both solvers run synchronously

        unsigned GetNumberOfParameters() const override
        {
            return 6;
        }
        static Params unpack(const ParametersType &p)
        {
            Params x;
            std::copy_n(p.data_block(), x.size(), x.begin());
            return x;
        }
        double GetValue(const ParametersType &p) const override
        {
            return -search->eval(unpack(p));
        }
        void GetDerivative(const ParametersType &p, DerivativeType &d) const override
        {
            const auto x = unpack(p);
            Params g{};
            if (!search->gradient(x, g) || !search->reliable(x, g)) throw UnreliableDerivative{};
            d.SetSize(g.size());
            std::copy(g.begin(), g.end(), d.data_block());
        }
    };

    bool runLBFGSB(Cost *cost)
    {
        Cost::ParametersType initial(6);
        using Solver = itk::LBFGSBOptimizer;
        auto solver = Solver::New();
        solver->SetCostFunction(cost);
        Solver::BoundValueType lower(6), upper(6);
        Solver::BoundSelectionType selection(6);
        selection.Fill(2); // both bounds
        for (unsigned i = 0; i < 6; ++i)
        {
            lower[i] = -bound[i];
            upper[i] = bound[i];
        }
        solver->SetBoundSelection(selection);
        solver->SetLowerBound(lower);
        solver->SetUpperBound(upper);
        solver->SetMaximumNumberOfCorrections(5);
        solver->SetMaximumNumberOfIterations(cfg.evaluations);
        solver->SetMaximumNumberOfEvaluations(cfg.evaluations);
        solver->SetProjectedGradientTolerance(1e-6);
        std::copy(best.begin(), best.end(), initial.data_block());
        solver->SetInitialPosition(initial);
        out.localSolver = "ITK L-BFGS-B";
        try
        {
            solver->StartOptimization();
            const auto stop = solver->GetStopConditionDescription();
            out.diagnostic += stop + "; ";
            // ITK 4.13 exposes the VNL termination code only as a description.
            if (stop.find("tolerance reached") != std::string::npos) return true;
        }
        catch (const UnreliableDerivative &)
        {
            out.diagnostic += "directional derivative check failed; ";
        }

        return false;
    }

    bool runPowell(Cost *cost)
    {
        Cost::ParametersType initial(6);
        auto solver = itk::PowellOptimizer::New();
        solver->SetCostFunction(cost);
        solver->SetCatchGetValueException(false); // propagate the shared budget stop
        solver->SetMaximumIteration(cfg.evaluations);
        solver->SetMaximumLineIteration(32);
        solver->SetStepLength(.5);
        solver->SetStepTolerance(.005);
        solver->SetValueTolerance(1e-8);
        std::copy(best.begin(), best.end(), initial.data_block());
        solver->SetInitialPosition(initial);
        out.localSolver = "ITK Powell";
        solver->StartOptimization();
        out.diagnostic += solver->GetStopConditionDescription() + "; ";
        return solver->GetCurrentIteration() < solver->GetMaximumIteration();
    }

    bool localSearch()
    {
        auto cost = Cost::New();
        cost->search = this;
        if (cfg.local == Local::Powell) return runPowell(cost);
        if (runLBFGSB(cost)) return true;
        return cfg.local == Local::Automatic && runPowell(cost);
    }

    void initialize()
    {
        out.seed = cfg.seed;
        for (double v : {cfg.scaleMm, cfg.scaleRad, cfg.limitMm, cfg.limitRad})
            require(std::isfinite(v) && v > 0, "Invalid Hybrid scale or bound");
        require(cfg.evaluations >= 2 && cfg.restarts <= 16 && std::isfinite(cfg.seconds) &&
                    cfg.seconds >= 0 && std::isfinite(cfg.alternativeScoreGap) &&
                    cfg.alternativeScoreGap >= 0,
                "Invalid Hybrid budget or score gap");
        require(cfg.local == Local::Automatic || cfg.local == Local::Powell || cfg.local == Local::LBFGSB,
                "Invalid local solver");
        for (int i = 0; i < 6; ++i)
        {
            bound[i] = i < 3 ? cfg.limitMm / cfg.scaleMm : cfg.limitRad / cfg.scaleRad;
            require(std::isfinite(bound[i]) && bound[i] > 0, "Invalid scaled bound");
        }

        fullBest.score = score(out.initial);
        ranked.push_back(fullBest);
    }

    void addLevelProbes()
    {
        Rigid::InputVectorType offset;
        for (int i = 0; i < 3; ++i)
        {
            require(std::isfinite(cfg.levelOffsetMm[i]), "Invalid level offset");
            offset[i] = cfg.levelOffsetMm[i];
        }
        if (offset.GetNorm() > 0)
        {
            auto delta = seed.TransformVector(offset);
            for (double sign : {-1., 1.})
            {
                Params p{};
                for (int i = 0; i < 3; ++i)
                    p[i] = sign * delta[i] / cfg.scaleMm;
                if (inside(p))
                    finalists.push_back(p);
                else
                    out.diagnostic += "level probe outside bounds; ";
            }
        }
    }

    void globalSearch()
    {
        CMAESOptimizer optimizer(cfg.seed);
        const auto objective = [this](const Params &x) { return eval(x); };
        const unsigned runs = cfg.restarts + 1;
        // Allocate roughly half the budget: two levels, nine draws per generation.
        const unsigned generations = std::max(1u, cfg.evaluations / (36 * runs));
        for (unsigned level : {4u, 2u})
        {
            stride = level;
            bestScore = -3;
            eval(best);
            for (unsigned restart = 0; restart < runs; ++restart)
            {
                const double sigma = (level == 4 ? 1.0 : 0.45) * (restart + 1);
                const auto winner = optimizer.Maximize(best, bound, generations, sigma, objective);
                if (winner.score >= -1) finalists.push_back(winner.motion);
            }
            if (bestScore < -1)
                out.diagnostic += "invalid coarse/intermediate support; ";
            else
                finalists.push_back(best);
        }
    }

    void restoreFullResolution()
    {
        stride = 1;
        best = fullBest.motion;
        bestScore = fullBest.score;
    }

    void rankFinalists()
    {
        restoreFullResolution();
        for (const auto &motion : finalists)
        {
            const double similarity = eval(motion);
            ranked.push_back({motion, similarity});
            fullBest = {best, bestScore};
        }
    }

    bool refineLocally()
    {
        fineStart = Clock::now();
        fineBegin = out.evaluations;
        if (!cfg.fullResolution)
        {
            reserve = 2; // reserve a common-grid comparison and final rendering
            stride = 2;
            bestScore = -3;
            eval(best);
        }
        return bestScore >= -1 && localSearch();
    }

    // Never compare scores from different grids, even on a budget exit.
    bool finalizeCandidate(bool settled)
    {
        if (fineBegin)
        {
            out.fineSeconds = std::chrono::duration<double>(Clock::now() - fineStart).count();
            out.fineEvaluations = out.evaluations - fineBegin;
        }
        if (stride == 1) return settled;
        const auto trial = best;
        restoreFullResolution();
        if (!fineBegin) return false;
        reserve = 1;
        try
        {
            eval(trial);
        }
        catch (const StopSearch &)
        {
            if (!out.budgetReached) out.diagnostic += "fine candidate not rescored: budget; ";
            out.budgetReached = true;
            return false;
        }
        return settled;
    }

    void checkAlternativesAndBounds()
    {
        for (int j = 0; j < 6; ++j)
            if (std::abs(best[j]) >= .999999 * bound[j]) out.atLimit = true;
        for (const auto &item : ranked)
        {
            auto diff = plus(item.motion, best, -1);
            if (item.score >= -1 && bestScore - item.score <= cfg.alternativeScoreGap && dot(diff, diff) > 1)
                out.alternative = true;
        }
        if (out.atLimit) out.diagnostic += "motion bound; ";
        if (out.alternative) out.diagnostic += "alternative pose; ";
    }

    bool run()
    {
        initialize();
        bool settled = false;
        try
        {
            addLevelProbes();
            globalSearch();
            rankFinalists();
            settled = refineLocally();
        }
        catch (const StopSearch &)
        {
            out.budgetReached = true;
            out.diagnostic +=
                out.evaluations + reserve >= cfg.evaluations ? "evaluation budget; " : "time budget; ";
        }
        settled = finalizeCandidate(settled);
        checkAlternativesAndBounds();
        return settled;
    }
};

HybridRefinement::HybridRefinement(const Registration::HybridOptions &options) : options_(options)
{
}

HybridRefinement::Outcome HybridRefinement::Optimize(const Rigid &seed, const Evaluator &evaluate,
                                                     Registration::Result &result,
                                                     Clock::time_point start) const
{
    require(bool(evaluate), "Hybrid requires a metric evaluator");
    Search search{options_, result, seed, evaluate, start};
    const bool settled = search.run();
    return {search.physicalMotion(search.best), settled};
}
} // namespace REGISTRATION_DRR
} // namespace SPINE
