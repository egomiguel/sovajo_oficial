#include "BiplanarRegistration.hpp"
#include "HybridRefinement.hpp"
#include <itkMetaDataObject.h>
#include <itkVersorRigid3DTransform.h>
#include <cmath>
#include <algorithm>
#include <fstream>
#include <iomanip>
#include <chrono>
#include <iostream>
#include <stdexcept>

using namespace SPINE::REGISTRATION_DRR;

namespace
{
ImageType3D::Pointer image(unsigned depth)
{
    auto result = ImageType3D::New();
    ImageType3D::SizeType size = {{32, 24, depth}};
    result->SetRegions(size);
    result->Allocate();
    for (unsigned i = 0; i < 32 * 24 * depth; ++i)
        result->GetBufferPointer()[i] = static_cast<short>(i % 101);
    return result;
}

void tag(ImageType3D::Pointer xray, const char* key, const std::string& value)
{
    itk::EncapsulateMetaData<std::string>(xray->GetMetaDataDictionary(), key, value);
}

#include "Comparison.inc"

// Isolate the local optimizers from projector noise with a known 6D optimum.
void checkLocalSolvers(const Rigid& seed)
{
    using Motion = HybridRefinement::Motion;
    for (auto local : {Reg::LocalMethod::LBFGSB, Reg::LocalMethod::Powell})
    {
        Reg::HybridOptions cfg;
        cfg.local = local;
        cfg.seconds = 0;
        cfg.evaluations = 800;
        cfg.scaleMm = cfg.scaleRad = 1;
        cfg.limitMm = cfg.limitRad = 1;
        const Motion target{{.2,-.3,.1,-.1,.3,-.2}};
        const auto evaluate = [&](const Motion& x, unsigned) {
            double error = 0;
            for (unsigned i=0; i<x.size(); ++i)
            {
                if (!(std::abs(x[i]) <= 1)) throw std::runtime_error("Motion outside bounds");
                error += (x[i]-target[i])*(x[i]-target[i]);
            }
            Reg::Metrics m;
            m.gradient.fill(1-error/10);
            return m;
        };
        Reg::Result result;
        result.initial = evaluate(Motion{},1);
        result.evaluations = 1;
        const auto fit = HybridRefinement(cfg).Optimize(seed,evaluate,result,Timer::now());
        if (!fit.settled || evaluate(fit.motion,1).gradient[0] < 1-1e-6)
            throw std::runtime_error(result.localSolver + ": " + result.diagnostic);
    }
}

template<class Call>
void expectInvalid(Call call, const char* view, const char* attribute)
{
    try { call(); }
    catch (const std::invalid_argument& error)
    {
        const std::string message = error.what();
        if (message.find(view) != std::string::npos &&
            message.find(attribute) != std::string::npos) return;
        throw;
    }
    throw std::runtime_error(std::string("Expected invalid_argument for ") + view + attribute);
}
}

int main(int argc,char** argv) try
{
    std::string mode;
    if (argc==3 && std::string(argv[1])=="--method") mode=argv[2];
    if (argc==2 && std::string(argv[1])=="--self-test") mode="self-test";
    else if (argc!=1 && mode!="classic" && mode!="hybrid" && mode!="compare")
        throw std::invalid_argument("BiplanarDicomTest --method classic|hybrid|compare");
    auto ct = image(16), ap = image(1), lateral = image(1);
    auto front = itk::VersorRigid3DTransform<double>::New();
    auto side = itk::VersorRigid3DTransform<double>::New();
    Rigid::OutputVectorType offset(0.0);
    offset[0] = 3;
    front->SetTranslation(offset);
    offset[0] = 5;
    side->SetTranslation(offset);
    Rigid::Pointer a = front.GetPointer(), b = side.GetPointer();
    // Parallel cameras, baseline 2 mm, landmarks at depth 10 mm.
    std::vector<PointTypeITK> points(3, PointTypeITK(0.0));
    for (auto& p : points) p[2] = 10;
    points[1][0] = 1;
    points[2][1] = 1;
    auto left = points, right = points;
    for (unsigned i = 0; i < 3; ++i)
    {
        left[i][0] = 15.5 + 4 * points[i][0];
        left[i][1] = 11.5 + 2 * points[i][1];
        right[i][0] = 15.5 + 3 * (points[i][0] - 2);
        right[i][1] = 11.5 + 6 * points[i][1];
        left[i][2] = right[i][2] = 0;
    }
    RegistroBiplanar::Options options;
    auto apSegmentation = MaskImage::New();
    auto latSegmentation = MaskImage::New();
    for (auto segmentation : {apSegmentation, latSegmentation})
    {
        segmentation->SetRegions(ap->GetLargestPossibleRegion());
        segmentation->Allocate();
        segmentation->FillBuffer(0);
    }
    apSegmentation->SetPixel({{5, 5, 0}}, 255);
    latSegmentation->SetPixel({{8, 8, 0}}, 1);
    options.apMask = CreateRegistrationMask(apSegmentation);
    options.lateralMask = RegistroBiplanar::CreateRegistrationMask(latSegmentation, mode.empty()?0:2);
    if (options.apMask->GetPixel({{5, 5, 0}}) != 0 ||
        options.apMask->GetPixel({{7, 5, 0}}) != 0 ||
        options.apMask->GetPixel({{5, 7, 0}}) != 0 ||
        options.apMask->GetPixel({{8, 5, 0}}) != 1 ||
        options.lateralMask->GetPixel({{8, 8, 0}}) != 0 ||
        (mode.empty() && options.lateralMask->GetPixel({{8, 9, 0}}) != 1))
        throw std::runtime_error("Unexpected registration mask");
    if (!mode.empty())
    {
        tag(ap,"0018|1110","100");
        tag(ap,"0018|1164","5\\2.5");
        tag(lateral,"0018|1110","120");
        tag(lateral,"0018|1164","2\\4");
        options.hybrid.seconds=0;
        options.hybrid.requireMasks=true;
        const Reg registration(options);
        const auto seed=registration.ComputeInitialPose(ap,lateral,a,b,points,left,right);
        if (mode=="self-test")
            return regression(options,ct,ap,lateral,a,b,seed);
        return compareMethods(mode,options,ct,ap,lateral,a,b,seed);
    }
    options.sweepsPerLevel = 1;
    checkLocalSolvers(*a);
    RegistroBiplanar automatic(options);
    BiplanarRegistration manual({40, 20, 15.5, 11.5}, {30, 60, 15.5, 11.5}, options);
    // CT and AP coincide in this fixture, so CT-to-bone equals AP-to-bone.
    const Rigid::Pointer externalCtToBone = a;
    const auto reference = manual.RegisterBiplanar(ct, ap, lateral, a, b, externalCtToBone);
    const auto initial = [&] {
        return automatic.ComputeInitialPose(ap, lateral, a, b, points, left, right);
    };
    const auto run = [&] { return automatic.RegisterBiplanar(ct, ap, lateral, a, b, externalCtToBone); };
    expectInvalid(initial, "AP", "0018|1110");
    tag(ap, "0018|1110", " 100 ");
    tag(ap, "0028|0030", "5\\2.5");
    expectInvalid(run, "AP", "0018|1164");
    tag(ap, "0018|1164", "5\\2.5");
    expectInvalid(initial, "Lateral", "0018|1110");
    tag(lateral, "0018|1110", "1.2E2");
    expectInvalid(run, "Lateral", "0018|1164");
    tag(lateral, "0018|1164", "2\\4");
    const auto result = run();
    const auto explicitClassic=automatic.RegisterBiplanar(ct,ap,lateral,a,b,externalCtToBone,Method::Classic);
    if (result.ncc!=explicitClassic.ncc || result.status!=explicitClassic.status ||
        result.ctToAP->GetOffset()!=explicitClassic.ctToAP->GetOffset() ||
        result.ctToAP->GetMatrix()!=explicitClassic.ctToAP->GetMatrix())
        throw std::runtime_error("Classic regression");
    if (result.ncc != reference.ncc || result.ncc[0] < -1 || result.ncc[1] < -1)
        throw std::runtime_error("Automatic and manual NCC mismatch or insufficient signal");
    const auto seed = initial();
    const auto example = RegistroBiplanar::RunExample(
        ct, ap, lateral, a, b, points, left, right, apSegmentation, latSegmentation);
    RegistroBiplanar::Options expectedOptions;
    expectedOptions.apMask = CreateRegistrationMask(apSegmentation);
    expectedOptions.lateralMask = CreateRegistrationMask(latSegmentation);
    const auto expected = RegistroBiplanar(expectedOptions).RegisterBiplanar(
        ct, ap, lateral, a, b, seed.ctToBone);
    if (example.result.ncc != expected.ncc)
        throw std::runtime_error("RunExample mask processing mismatch");
    for (const auto& p : points)
        if (!(seed.ctToAP->TransformPoint(p).EuclideanDistanceTo(p) < 1e-6))
            throw std::runtime_error("Unexpected initial pose");
    for (const char* value : {"", "2", "2\\", "\\4", "2\\4\\5", "0\\4", "2\\-1", "NaN\\4", "2\\4x"})
    {
        tag(lateral, "0018|1164", value);
        expectInvalid(run, "Lateral", "0018|1164");
    }
    tag(lateral, "0018|1164", "2\\4");
    for (const char* value : {"", "0", "-1", "inf", "100mm", "1e999"})
    {
        tag(ap, "0018|1110", value);
        expectInvalid(initial, "AP", "0018|1110");
    }
    ap = image(2);
    expectInvalid(run, "AP", "dimensions");
    ap = nullptr;
    expectInvalid(initial, "AP", "null image");
    return 0;
}
catch (const std::exception& error)
{
    std::cerr << error.what() << std::endl;
    return 1;
}
