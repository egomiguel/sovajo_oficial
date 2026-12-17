using Reg=BiplanarRegistration;
using Method=Reg::RefinementMethod;
using Timer=std::chrono::steady_clock;

void saveView(const std::string& name,ImageType3D::Pointer xray,DRRImage::Pointer drr)
{
    const auto size=drr->GetLargestPossibleRegion().GetSize();
    const auto n=size[0]*size[1];
    const auto* d=drr->GetBufferPointer();
    const auto* x=xray->GetBufferPointer();
    std::ofstream raw(name+".mha",std::ios::binary), overlay(name+".ppm",std::ios::binary);
    raw<<"ObjectType = Image\nNDims = 3\nBinaryData = True\nBinaryDataByteOrderMSB = False\n"
       <<"DimSize = "<<size[0]<<" "<<size[1]<<" 1\nElementType = MET_FLOAT\nElementDataFile = LOCAL\n";
    raw.write(reinterpret_cast<const char*>(d),n*sizeof(float));
    overlay<<"P6\n"<<size[0]<<" "<<size[1]<<"\n255\n";
    auto dx=std::minmax_element(x,x+n);
    auto dd=std::minmax_element(d,d+n);
    for (size_t i=0;i<n;++i)
    {
        int red=int(255.*(x[i]-*dx.first)/std::max(1,int(*dx.second-*dx.first)));
        int cyan=int(255.*(d[i]-*dd.first)/std::max(1e-12f,*dd.second-*dd.first));
        overlay.put(char(red)).put(char(cyan)).put(char(cyan));
    }
    raw.close(); overlay.close();
    if (!raw || !overlay) throw std::runtime_error("Cannot save "+name);
}

double angleDegrees(Rigid::Pointer a,Rigid::Pointer b)
{
    double trace=0;
    for (int i=0;i<3;++i) for (int j=0;j<3;++j)
        trace+=a->GetMatrix()[i][j]*b->GetMatrix()[i][j];
    return std::acos(std::min(1.,std::max(-1.,(trace-1)/2)))*180/std::acos(-1.);
}

int compareMethods(std::string mode,const Reg::Options& options,ImageType3D::Pointer ct,
                   ImageType3D::Pointer ap,ImageType3D::Pointer lateral,
                   Rigid::Pointer a,Rigid::Pointer b,const Reg::InitialPose& seed)
{
    std::cout<<"Synthetic DICOM tags only; experimental, no clinical use\nrayGapMm: ";
    for (double v:seed.rayGapMm) std::cout<<v<<" ";
    std::cout<<" rmsPixels: "<<seed.rmsPixels[0]<<" "<<seed.rmsPixels[1]<<"\n";
    Reg::Result results[2];
    std::string names[]={"classic","hybrid"}, errors[2];
    double ms[2]{};
    bool ok[2]{};
    int failures=0;
    for (int i=0;i<2;++i)
    {
        if (mode!="compare" && mode!=names[i]) continue;
        const Reg registration(options);
        auto start=Timer::now();
        try
        {
            // Both calls read the same CT->bone transform; neither modifies it.
            results[i]=i==0 ?
                registration.RegisterBiplanar(ct,ap,lateral,a,b,seed.ctToBone,Method::Classic) :
                registration.RegisterBiplanar(ct,ap,lateral,a,b,seed.ctToBone,Method::Hybrid);
            ok[i]=true;
        }
        catch (const std::exception& e) { errors[i]=e.what(); ++failures; }
        ms[i]=std::chrono::duration<double,std::milli>(Timer::now()-start).count();
        if (ok[i]) try
        {
            saveView(names[i]+"_AP",ap,results[i].drrAP);
            saveView(names[i]+"_lateral",lateral,results[i].drrLateral);
        }
        catch (const std::exception& e) { errors[i]=e.what(); ++failures; }
    }
    auto row=[&](std::string label,auto value) {
        std::cout<<std::left<<std::setw(24)<<label;
        for (int i=0;i<2;++i) if (mode=="compare" || mode==names[i])
            std::cout<<" | "<<std::setw(28)<<value(i);
        std::cout<<"\n";
    };
    row("method",[&](int i){return names[i];});
    row("numeric status",[&](int i){
        if (!ok[i]) return "exception";
        switch (results[i].status)
        {
        case Reg::Status::Candidate:return "candidate";
        case Reg::Status::SearchBudgetReached:return "budget";
        case Reg::Status::InsufficientSignal:return "invalid signal";
        default:return "local failure";
        }
    });
    row("verification",[&](int i){return results[i].verification;});
    row("clinical rejection",[&](int){return "no independent validation";});
    row("diagnostic",[&](int i){return errors[i]+" "+results[i].diagnostic;});
    row("seed",[&](int i){return i?std::to_string(options.hybrid.seed):"deterministic";});
    row("local",[&](int i){return i?results[i].localSolver:"coordinates";});
    row("evaluations",[&](int i){return results[i].evaluations;});
    row("projections",[&](int i){return results[i].projections;});
    for (int j=0;j<2;++j)
    {
        std::string view=j?"lateral ":"AP ";
        row(view+"coverage",[&](int i){return results[i].finalMetrics.coverage[j];});
        for (bool gc:{false,true})
        {
            auto get=[&](const Reg::Metrics& m){return gc?m.gradient[j]:m.intensity[j];};
            for (bool delta:{false,true})
                row(view+(gc?"GC":"NCC")+(delta?" improvement":""),[&](int i){
                    double f=get(results[i].finalMetrics), s=get(results[i].initial);
                    return f < -1 || (delta && s < -1)?std::string("NA"):std::to_string(delta?f-s:f);
                });
        }
    }
    row("elapsed ms",[&](int i){return ms[i];});
    row("fine ms (Hybrid)",[&](int i){return i?std::to_string(results[i].fineSeconds*1000):"NA";});
    row("fine evals (Hybrid)",[&](int i){return i?std::to_string(results[i].fineEvaluations):"NA";});
    if (ok[0] && ok[1])
    {
        PointTypeITK pivot;
        itk::ContinuousIndex<double,3> idx;
        auto region=ct->GetLargestPossibleRegion();
        for (int i=0;i<3;++i) idx[i]=region.GetIndex()[i]+(region.GetSize()[i]-1)*.5;
        ct->TransformContinuousIndexToPhysicalPoint(idx,pivot);
        auto p=results[0].ctToBone,q=results[1].ctToBone;
        std::cout<<"Discrepancia entre metodos: "<<p->TransformPoint(pivot).EuclideanDistanceTo(q->TransformPoint(pivot))
                 <<" mm, "<<angleDegrees(p,q)<<" deg (not TRE)\n";
    }
    return failures?1:0;
}

int regression(Reg::Options options,ImageType3D::Pointer ct,ImageType3D::Pointer ap,
               ImageType3D::Pointer lat,Rigid::Pointer a,Rigid::Pointer b,const Reg::InitialPose& seed)
{
    options.sweepsPerLevel=1;
    options.hybrid.evaluations=110;
    auto run=[&](Method method) {
        return Reg(options).RegisterBiplanar(ct,ap,lat,a,b,seed.ctToBone,method);
    };
    auto same=[](const Reg::Result& x,const Reg::Result& y) {
        if (x.ctToBone->GetMatrix()!=y.ctToBone->GetMatrix() ||
            x.ctToBone->GetOffset()!=y.ctToBone->GetOffset() || x.ncc!=y.ncc ||
            x.finalMetrics.gradient!=y.finalMetrics.gradient || x.status!=y.status)
            throw std::runtime_error("Nondeterministic pose or score");
    };
    auto invalid=[&](Method method) {
        try { run(method); } catch (const std::invalid_argument&) {return;}
        throw std::runtime_error("Expected invalid input rejection");
    };
    invalid(static_cast<Method>(99));
    auto edge=MaskImage::New();
    edge->SetRegions(ap->GetLargestPossibleRegion());
    edge->Allocate(); edge->FillBuffer(0);
    edge->SetPixel({{0,0,0}},1);
    edge->SetPixel({{5,5,0}},7);
    options.apMask=CreateRegistrationMask(edge);
    auto c=run(Method::Classic);
    auto h=run(Method::Hybrid);
    if (h.finalMetrics.gradient[0]<-1 || h.finalMetrics.gradient[1]<-1)
        throw std::runtime_error("Invalid hybrid fixture");
    same(h,run(Method::Hybrid)); same(c,run(Method::Classic));
    for (size_t i=0;i<32*24;++i)
    {
        if (!options.apMask->GetBufferPointer()[i]) ap->GetBufferPointer()[i]=30000;
        if (!options.lateralMask->GetBufferPointer()[i]) lat->GetBufferPointer()[i]=-30000;
    }
    same(h,run(Method::Hybrid));
    auto original=options.apMask;
    options.apMask=nullptr; invalid(Method::Hybrid);
    options.apMask=edge;
    edge->FillBuffer(0);
    if (run(Method::Hybrid).status!=Reg::Status::InsufficientSignal)
        throw std::runtime_error("Accepted empty support");
    edge->FillBuffer(1);
    auto origin=edge->GetOrigin(); origin[0]+=1; edge->SetOrigin(origin);
    invalid(Method::Hybrid);
    options.apMask=original;
    options.hybrid.seconds=1e-12;
    if (!run(Method::Hybrid).budgetReached) throw std::runtime_error("Time budget ignored");
    options.hybrid.seconds=0;
    options.hybrid.fullResolution=false;
    auto reduced=run(Method::Hybrid);
    if (reduced.evaluations>options.hybrid.evaluations ||
        reduced.finalMetrics.gradient[0]+reduced.finalMetrics.gradient[1] <
        reduced.initial.gradient[0]+reduced.initial.gradient[1])
        throw std::runtime_error("Reduced-grid selection failed");
    options.hybrid.fullResolution=true;
    options.hybrid.evaluations=2;
    if (!run(Method::Hybrid).budgetReached) throw std::runtime_error("Budget ignored");
    options.hybrid.evaluations=120;
    options.hybrid.levelOffsetMm={{0,4,0}};
    options.hybrid.alternativeScoreGap=2; // exercise warning, not a clinical threshold
    if (!run(Method::Hybrid).alternative) throw std::runtime_error("Missed competing pose");
    options.hybrid.alternativeScoreGap=.01;
    options.hybrid.levelOffsetMm={{0,0,0}};

    // Independent synthetic truth: render a specified external transform, not
    // the landmark fit. The two-evaluation budget leaves only seed and output.
    auto truth=itk::VersorRigid3DTransform<double>::New();
    Rigid::OutputVectorType shift(0.);
    shift[0]=.7; shift[1]=-.4; shift[2]=1.2;
    truth->SetTranslation(shift);
    auto renderOptions=options;
    renderOptions.hybrid.evaluations=2;
    // Place the synthetic volume in front of both cameras, centred on their rays.
    auto originCT=ct->GetOrigin();
    originCT[0]=-15.5; originCT[1]=-11.5; originCT[2]=20;
    ct->SetOrigin(originCT);
    std::ofstream report("synthetic-results.txt");
    if (!report) throw std::runtime_error("Cannot create synthetic report");
    for (std::string scenario:{"known","noise","metal","calibration","level"})
    {
        tag(ap,"0018|1110","100");
        if (scenario=="level")
        {
            // Repeating dense blocks, 4 mm apart, with a one-level seed error.
            for (int z=0;z<16;++z) for (int y=0;y<24;++y) for (int x=0;x<32;++x)
                ct->GetBufferPointer()[(z*24+y)*32+x]=
                    (y%4<2 && (x-16)*(x-16)+(z-8)*(z-8)<36)?900:-1000;
            shift.Fill(0); shift[1]=4; truth->SetTranslation(shift);
        }
        // The synthetic ground truth is defined in AP, independently of the seed.
        auto truthToBone = itk::VersorRigid3DTransform<double>::New();
        truthToBone->SetMatrix(a->GetMatrix() * truth->GetMatrix());
        truthToBone->SetOffset(a->TransformVector(truth->GetOffset()) + a->GetOffset());
        auto simulated = Reg(renderOptions).RegisterBiplanar(
            ct, ap, lat, a, b, truthToBone.GetPointer(), Method::Hybrid);
        if ((simulated.ctToAP->GetOffset() - truth->GetOffset()).GetNorm() > 1e-10 ||
            simulated.ctToBone.GetPointer() == truthToBone.GetPointer())
            throw std::runtime_error("External CT-to-bone seed was transformed twice or aliased");
        for (int i=0;i<32*24;++i)
        {
            int noise=scenario=="noise"?(i*37%101)-50:0;
            ap->GetBufferPointer()[i]=short(simulated.drrAP->GetBufferPointer()[i]*500+noise);
            lat->GetBufferPointer()[i]=short(simulated.drrLateral->GetBufferPointer()[i]*500-noise);
            if (scenario=="metal" && i%32==16) ap->GetBufferPointer()[i]=30000;
        }
        if (scenario=="calibration") tag(ap,"0018|1110","110");
        else tag(ap,"0018|1110","100");
        options.hybrid.levelOffsetMm={{0,scenario=="level"?4.:0.,0}};
        for (int variant=0;variant<4;++variant)
        {
            options.hybrid.local=variant==2?Reg::LocalMethod::LBFGSB:Reg::LocalMethod::Powell;
            options.hybrid.intensityObjective=variant==3;
            auto start=Timer::now();
            auto r=run(variant?Method::Hybrid:Method::Classic);
            PointTypeITK target;
            target[0]=2; target[1]=1; target[2]=28;
            report<<scenario<<" variant="<<variant<<" synthetic TRE(mm)="
                     <<truth->TransformPoint(target).EuclideanDistanceTo(r.ctToAP->TransformPoint(target))
                     <<" deg="<<angleDegrees(truth.GetPointer(),r.ctToAP)
                     <<" ms="<<std::chrono::duration<double,std::milli>(Timer::now()-start).count()
                     <<" status="<<int(r.status)<<" "<<r.localSolver<<" "<<r.diagnostic<<"\n";
            if (!std::isfinite(r.finalMetrics.gradient[0]) || r.verification!="no verificado" ||
                r.status==Reg::Status::InsufficientSignal ||
                (variant && (r.evaluations>options.hybrid.evaluations || r.projections!=2*r.evaluations)))
                throw std::runtime_error("Invalid experimental output");
        }
    }
    return 0;
}
