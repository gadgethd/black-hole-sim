#include "checks.hpp"
#include "photometry.hpp"
#include <cstdio>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <chrono>

namespace umbra {
namespace {
void require(bool value,const Str& reason){
    if(!value)throw std::runtime_error("Validation failed: "+reason);
}
struct Errors {
    int n=0,wrong=0,exhausted=0,nonfinite=0,large=0,hits[3]{};
    int boundaryMiss=0;
    double sum=0,worst=0,maxBoundaryPixels=0;
    std::vector<double> residuals;
};
void compare(const std::vector<RayValue>& data,const Scan& s,Errors& e,int gridCase=-1){
    auto view=s.view;
    auto cam=gr::camera(view.r,s.spin,view.theta,0.,view.rain);
    auto f=view.axes();
    const bool full=gridCase>=0;
    // Closed-form shadow for an inward-facing, static Schwarzschild
    // camera outside the photon sphere. Project through its actual lens.
    double radius=0;
    if(full&&gridCase<2){
        double sin2=27.*(1.-2./view.r)/sq(view.r);
        radius=.5*s.height*std::sqrt(sin2/(1.-sin2))/f.tanHalf;
    }
    for(int j=0;j<s.height;j++)for(int i=0;i<s.width;i++){
        auto& v=data[j*s.width+i];
        if(!(std::isfinite(v.x)&&std::isfinite(v.y)&&std::isfinite(v.z)&&std::isfinite(v.w)))++e.nonfinite;
        int kind=v.w>0?1:v.w<0?2:v.x<0?3:0;
        if(kind==3)++e.exhausted;
        if(radius>0){
            double gap=std::hypot(i+.5-s.width*.5,j+.5-s.height*.5)-radius;
            if(kind!=(gap<0?0:2)){
                ++e.boundaryMiss;
                e.maxBoundaryPixels=std::max(e.maxBoundaryPixels,std::abs(gap));
            }
        }
        // Change the offset of the sampling lattice for each view. All
        // pixels are checked above for invalid and exhausted solutions.
        if(full){
            if(i%16!=(gridCase*3+1)%16||j%16!=(gridCase*5+3)%16)continue;
        }else if((i%4)!=j%4)continue;
        ++e.n;
        auto d=f.sight(((2.*i+1)/s.width-1)*s.aspect+s.shiftX,(2.*j+1)/s.height-1+s.shiftY);
        auto h=gr::trace(cam,{d.x,d.y,d.z},s.inner,s.outer,full?.009:.018,full?5000:2304);
        if(kind!=h.kind||kind==3){++e.wrong;continue;}
        ++e.hits[kind];
        double error=0;
        if(kind==2)error=std::sqrt(sq(v.x-h.sky.x)+sq(v.y-h.sky.y)+sq(v.z-h.sky.z));
        if(kind==1){
            double order=std::round(v.y/8);
            double angle=std::abs(wrapped(v.y-8*order-h.phi));
            error=std::max({angle,std::abs(v.x-h.r)/h.r,std::abs(v.z-h.dt)/(1+std::abs(h.dt)),std::abs(order-h.order)});
        }
        if(kind)error=std::max(error,std::abs(std::abs(v.w)/h.g-1.));
        if(full&&kind)e.residuals.push_back(error);
        if(error>.01)++e.large;
        e.worst=std::max(e.worst,error);e.sum+=error;
    }
}
Scene validationScene(int index){
    Scene s;
    if(index<2){
        s.disk=false;s.spin=0;s.view.roll=0;
        s.view.r=index?6.:40.;s.view.fov=(index?109.:37.5)*rad;
    }
    if(index==2){s.spin=0;s.view.theta=89.999*rad;}
    if(index==3){s.spin=.998;s.view.theta=.002;s.view.r=19;}
    if(index==4){s.spin=-.998;s.view.theta=1.3;s.view.r=22;}
    if(index==5){s.spin=.998;s.disk=false;s.view.r=10;s.view.fov=90*rad;}
    if(index>=6){
        s.spin=index<8?0.:index<10?.998:-.998;
        Flight flight(s.spin);
        flight.seek(index%2?fallLimit:fallHorizon);
        s.view=flight.camera();
    }
    return s;
}
// Validate the light before exposure, scatter, tone mapping or the UI.
// Image-order colors let a CPU quadrature test both subpixel sampling and
// the sparse CUDA lookup without comparing implementation-specific hashes.
void validateRadiance(Render& renderer){
    constexpr int w=160,h=90;
    std::vector<RayValue> light(w*h);
    Scene scene;
    scene.sky=scene.turbulence=scene.optics=0;
    auto s=renderer.prepare(scene,w,h,1,Quality::Settled);
    const auto endpoints=renderer.readback(s,renderer.cuda);
    auto measure=[&](Layer layer){
        scene.layer=layer;
        renderer.render(scene,s,w,h);
        renderer.primary.light.bind();
        glReadPixels(0,0,w,h,GL_RGBA,GL_FLOAT,light.data());
        ensureGL("Checking linear radiance");
    };
    measure(Layer::Order);
    auto cam=gr::camera(s.view.r,s.spin,s.view.theta,0.,false);
    auto axes=s.view.axes();
    const V palette[]={{.056,.135,.18},{.038,.91,.85},{2.,.47,.019},{3.,2.6,2.5}};
    double total=0;
    int n=0,bad=0,mixed=0;
    int grid=s.refine*2;
    for(int y=1;y<h-1;y++)for(int x=1;x<w-1;x++){
        int p=y*w+x;
        bool edge=false;
        for(int q:{p+1,p-1,p+w,p-w}){
            const auto& a=endpoints[p];
            const auto& b=endpoints[q];
            edge|=(a.w>0)!=(b.w>0)||(a.w>0&&b.w>0&&std::round(a.y/8)!=std::round(b.y/8));
        }
        if(!edge)continue;
        V exact{};
        int first=-2;
        bool multiple=false;
        for(int j=0;j<grid;j++)for(int i=0;i<grid;i++){
            auto d=axes.sight((2*(x+(i+.5)/grid)/w-1)*s.aspect,2*(y+(j+.5)/grid)/h-1);
            auto z=gr::trace(cam,{d.x,d.y,d.z},s.inner,s.outer,.015,2800);
            int source=z.kind==1?std::min(3,z.order):-1;
            if(source>=0)exact=exact+palette[source];
            if(first==-2)first=source;
            if(first!=source)multiple=true;
        }
        if(multiple)++mixed;
        V actual{light[p].x,light[p].y,light[p].z};
        double error=(actual-exact*(1./(grid*grid))).length();
        require(std::isfinite(error),"Nonfinite subpixel radiance");
        total+=error;
        if(error>.005)++bad;
        ++n;
    }
    require(n>100&&mixed>30,"Insufficient edge variation");
    std::cout<<"Linear image order, "<<grid*grid<<" rays per refined pixel, "<<n
             <<" edge pixels, "<<mixed<<" mixed, mean RGB error "<<total/n<<", outliers "<<bad<<"\n";
    require(total/n<.004&&bad<n/40,"Subpixel quadrature error");

    s.refine=0;
    measure(Layer::Visible);
    double peak=disk::temperature(renderer.table.peak,scene.mass,.07,scene.spin);
    double gain=.65*photometry::inverse_y(peak);
    int count=0;
    double worst=0;
    for(int i=0;i<w*h;i+=7){
        auto ray=endpoints[i];
        if(ray.w<=0||ray.x<s.inner+.05||ray.x>s.outer-.05)continue;
        double t=clamp((1.-ray.x/s.outer)/.38,0.,1.);
        double flux=disk::flux(ray.x,scene.spin)*t*t*(3-2*t);
        double temp=disk::temperature(flux,scene.mass,scene.edd,scene.spin);
        auto rgb=photometry::sample(ray.w*temp);
        V predicted{std::max(0.,rgb[0]),std::max(0.,rgb[1]),std::max(0.,rgb[2])};
        V actual{light[i].x,light[i].y,light[i].z};
        double err=(actual-predicted*gain).length()/(.02+gain*predicted.length());
        require(std::isfinite(err),"Nonfinite optical radiance");
        worst=std::max(worst,err);++count;
    }
    std::cout<<"Visible band, "<<count<<" disc samples, worst normalized RGB error "<<worst<<"\n";
    require(count>100&&worst<.008,"Optical spectrum mismatch");

    // A dark gap inside a radiating surface points to a filter or
    // numerical issue. Exclude the physical zero-flux inner and outer rims.
    scene.turbulence=1.16;
    measure(Layer::Thermal);
    int missing=0,sampled=0;
    for(int i=0;i<w*h;i++){
        auto h0=endpoints[i],rgb=light[i];
        require(std::isfinite(rgb.x+rgb.y+rgb.z),"Nonfinite thermal radiance");
        if(h0.w<.42||h0.x<s.inner+.6||h0.x>.84*s.outer)continue;
        ++sampled;
        if(!(rgb.x+rgb.y+rgb.z>0))++missing;
    }
    std::cout<<"Thermal surface, "<<missing<<" dropouts in "<<sampled<<" interior samples.\n";
    require(sampled>500&&missing==0,"Thermal source dropout");

    // Integrate unbinned light independently for every phase. This tests
    // the angular sign, projected pixel area, time delay and order routing
    // of the GPU detector without assuming exact floating-point bin edges.
    scene.emitter=8.;scene.emitterPhase=echo::phase0;scene.background=0.;
    measure(Layer::Visible);
    double worstSpot=0;int bright=0;
    std::array<echo::Sample,echo::samples> reference{};
    double pixelArea=4.*s.aspect*sq(axes.tanHalf)/(w*h);
    double omega=orbit::omega(scene.emitter,scene.spin);
    double scale=disk::temperature(6.*renderer.table.peak,scene.mass,scene.edd,scene.spin);
    for(int i=0;i<w*h;i++){
        auto ray=endpoints[i];
        if(ray.w<=0)continue;
        double dr=(ray.x/scene.emitter-1.)/echo::sigma;
        if(std::abs(dr)>echo::cutoff)continue;
        int order=int(std::round(ray.y/8.));
        double phi=ray.y-8.*order+omega*ray.z;
        double x=(2.*(i%w+.5)/w-1)*s.aspect,y=2.*(i/w+.5)/h-1;
        auto direction=axes.sight(x,y);
        double wt=pixelArea*sq(sq(dot(direction,axes.forward)*ray.w));
        auto signal=[&](double phase){
            double angle=wrapped(phi-phase)/echo::sigma;
            return std::abs(angle)>echo::cutoff?0.:std::exp(-.5*(sq(dr)+sq(angle)));
        };
        for(int k=0;k<echo::samples;k++){
            double weight=wt*signal(2*pi*k/echo::samples);
            auto& m=reference[k].image[std::min(2,order)];
            m.flux+=weight;m.delay+=weight*ray.z;m.g+=weight*ray.w;
        }
        double amp=signal(scene.emitterPhase);
        if(amp>.05){
            auto rgb=photometry::sample(scale*std::pow(amp,.25)*ray.w);
            V predicted{std::max(0.,rgb[0]),std::max(0.,rgb[1]),std::max(0.,rgb[2])};
            V actual{light[i].x,light[i].y,light[i].z};
            double e=(actual-predicted*gain).length()/(.02+gain*predicted.length());
            require(std::isfinite(e),"Nonfinite retarded emission");
            worstSpot=std::max(worstSpot,e);bright++;
        }
    }
    double largest=0;
    for(int j=0;j<echo::orders;j++){
        V err{},sum{};
        for(int k=0;k<echo::samples;k++){
            const auto& r=reference[k].image[j];
            auto& m=renderer.curve.data[k].image[j];
            err=err+V{std::abs(m.flux-r.flux),std::abs(m.flux*m.delay-r.delay),std::abs(m.flux*m.g-r.g)};
            sum=sum+V{r.flux,r.delay,r.g};
        }
        if(sum.x>0)largest=std::max({largest,err.x/sum.x,err.y/sum.y,err.z/sum.z});
        else require(err.x==0,"Flux in an absent image order");
    }
    std::cout<<"Echoes, "<<bright<<" emitter samples, worst RGB error "<<worstSpot
             <<", maximum relative L1 moment error "<<largest<<"\n";
    require(largest<.001&&renderer.curve.peak>0.&&bright>3&&worstSpot<.014,"Light curve photometry");
}
void validateDetector(Render& renderer){
    // Independently integrate one orbit. Averaging the angular Gaussian
    // analytically removes all dependence on the ray's phase and delay.
    // Read back both levels to check coverage, subpixel areas and seams.
    Scene scene;
    scene.emitter=8;scene.emitterPhase=echo::phase0;
    constexpr int w=65,h=37; // deliberate partial mask tiles
    auto s=renderer.prepare(scene,w,h,1,Quality::Settled,.31f,-.08f);
    s.refine=1;
    auto base=renderer.readback(s,renderer.cuda);
    renderer.render(scene,s,w,h);
    int count=renderer.extraRays();
    require(renderer.subrings>0&&renderer.edges>0&&count>0&&count<=4194304,"Refined ray budget");
    const auto& atlas=renderer.bundles;
    std::vector<RayValue> rays(size_t(atlas.w)*atlas.h);
    atlas.bind();glReadPixels(0,0,atlas.w,atlas.h,GL_RGBA,GL_FLOAT,rays.data());
    const auto& list=renderer.parents;
    std::vector<std::array<float,2>> pixels(size_t(list.w)*list.h);
    list.bind();glReadPixels(0,0,list.w,list.h,GL_RG,GL_FLOAT,pixels.data());
    ensureGL("Detector verification");
    auto frame=s.view.axes();
    double element=4.*s.aspect*sq(frame.tanHalf)/(w*h);
    double norm=echo::sigma*std::erf(echo::cutoff/std::sqrt(2.))/std::sqrt(2*pi);
    double exact[3]{},measured[3]{};
    auto contribution=[&](RayValue v,double x,double y,int side){
        if(!(v.w>0))return;
        int order=std::min(2,int(std::round(v.y/8)));
        double dr=(v.x/scene.emitter-1.)/echo::sigma;
        if(std::abs(dr)>echo::cutoff)return;
        auto d=frame.sight((2*x/w-1)*s.aspect+s.shiftX,(2*y/h-1)+s.shiftY);
        double factor=dot(d,frame.forward)*v.w;
        exact[order]+=norm*element*sq(sq(factor))*std::exp(-.5*sq(dr))/sq(side);
    };
    int k=0;
    for(int i=0;i<renderer.edges+renderer.subrings;i++){
        auto p=pixels[i];
        require(p[0]>=0&&p[0]<w&&p[1]>=0&&p[1]<h,"Detector pixel address");
        auto& parent=base[int(p[0])+w*int(p[1])];
        require(parent.z!=-1.e10f,"Repeated detector pixel");
        parent={0,0,-1.e10f,0};
        int n=i<renderer.edges?renderer.edgeSide:renderer.ringSide;
        for(int y=0;y<n;y++)for(int x=0;x<n;x++)
            contribution(rays[k++],p[0]+(x+.5)/n,p[1]+(y+.5)/n,n);
    }
    require(k==count,"Detector bundle count");
    for(int i=0;i<w*h;i++)contribution(base[i],i%w+.5,i/w+.5,1);
    for(auto& row:renderer.curve.data)for(int j=0;j<3;j++)
        measured[j]+=row.image[j].flux/echo::samples;
    double worst=0;
    for(int j=0;j<3;j++){
        require(exact[j]>0&&std::isfinite(measured[j]),"Missing detector image order");
        worst=std::max(worst,std::abs(measured[j]/exact[j]-1.));
    }
    std::cout<<"Refined light curve, "<<count<<" subrays, worst cycle mean error "<<worst<<"\n";
    require(worst<.0003,"Emitter flux conservation");
}
double now(){return double(SDL_GetPerformanceCounter())/SDL_GetPerformanceFrequency();}
}
void validate(App& app){
    auto& render=app.renderer;
    const auto before=app.sim;
    for(bool gpu:{false,true}){
        if(gpu&&!render.cuda)continue;
        Errors e;
        for(int j=0;j<7;j++){
            Scene s;
            if(j==0)s.spin=0;
            if(j==2){s.spin=-.98;s.view.theta=1.35;s.view.r=23;}
            if(j==3){s.spin=.998;s.view.theta=.11;s.view.r=6;}
            if(j>=4){
                s.spin=j==4?.88:j==5?.998:0.;
                s.view.r=j==4?orbit::horizon(s.spin):j==5?1.015:.14;
                s.view.stereo=s.view.rain=true;s.view.fov=153*rad;
                s.view.yaw=.4;s.view.pitch=.15;s.view.theta=76*rad;
            }
            auto scan=render.prepare(s,160,90,1,Quality::Native,.02f,0);
            auto map=render.readback(scan,gpu);
            compare(map,scan,e);
        }
        std::cout<<(gpu?"CUDA":"GL 4.1")<<" vs double reference. Samples "<<e.n<<", capture "<<e.hits[0]
                 <<", disc "<<e.hits[1]<<", sky "<<e.hits[2]<<", mismatches "<<e.wrong
                 <<", residual >1% or 0.01 rad "<<e.large<<", mean residual "<<e.sum/e.n
                 <<", worst "<<e.worst<<", nonfinite "<<e.nonfinite<<", exhausted "<<e.exhausted<<"\n";
        require(!e.nonfinite&&e.wrong<=e.n/1000&&e.large<=e.n/500&&e.exhausted<=3,"GPU endpoint disagreement");
        require(e.hits[0]>200&&e.hits[1]>200&&e.hits[2]>200,"No dynamic range in transfer map");
    }
    validateRadiance(render);
    validateDetector(render);
    app.sim=before;
    app.update(0,true);app.draw();
    auto& target=render.primary.display;
    std::vector<unsigned char> pixels(size_t(target.w)*target.h*4);
    target.bind();glReadPixels(0,0,target.w,target.h,GL_RGBA,GL_UNSIGNED_BYTE,pixels.data());
    unsigned bright=0,dark=0;
    for(size_t i=0;i<pixels.size();i+=4){
        if(pixels[i]+pixels[i+1]+pixels[i+2]>440)bright++;
        if(pixels[i]+pixels[i+1]+pixels[i+2]<100)dark++;
    }
    require(bright>50&&dark>50,"Final framebuffer lacks light or shadow");
    std::cout<<"Framebuffer validation passed, "<<bright<<" bright and "<<dark<<" dark pixels.\n";
}
void validate4K(App& a){
    constexpr int width=3840,height=2160,cases=12;
    auto& render=a.renderer;
    for(bool cuda:{false,true}){
        if(cuda&&!render.cuda)continue;
        const char* backend=cuda?"CUDA":"GL 4.1";
        int total=0,wrong=0,large=0;
        for(int i=0;i<cases;i++){
            auto scene=validationScene(i);
            auto scan=render.prepare(scene,width,height,1,Quality::Adaptive);
            scan.refine=0; // Inspect the actual primary rays before averaging.
            Errors e;
            compare(render.readback(scan,cuda),scan,e,i);
            std::sort(e.residuals.begin(),e.residuals.end());
            double p99=e.residuals.empty()?0:e.residuals[e.residuals.size()*99/100];
            std::cout<<backend<<" 4K case "<<i<<", step "<<scan.step
                     <<", reference "<<e.n<<", class mismatches "<<e.wrong
                     <<", nonfinite "<<e.nonfinite<<", exhausted "<<e.exhausted
                     <<", p99 residual "<<p99<<", above 0.01 "<<e.large;
            if(i<2)std::cout<<", shadow disagreements "<<e.boundaryMiss
                            <<", furthest "<<e.maxBoundaryPixels<<" px";
            std::cout<<std::endl;
            require(e.n==32400&&!e.nonfinite&&e.exhausted<10,"4K primary ray map");
            require(e.maxBoundaryPixels<.05,"4K Schwarzschild shadow width");
            require(e.wrong<10&&p99<.002&&e.large<65,"4K reference residuals");
            total+=e.n;wrong+=e.wrong;large+=e.large;
        }
        std::cout<<backend<<" 4K validation passed, "<<cases*width*height<<" pixels, "
                 <<total<<" reference samples, "<<wrong<<" mismatches, "
                 <<large<<" residuals above 0.01\n";
    }
}
void verifyControls(App& a){
    auto step=[&]{a.update(.001,true);a.draw();};
    auto click=[&](float x,float y){
        int w=a.width,h=a.height;
        if(!a.hidden)SDL_GetWindowSize(a.window,&w,&h);
        SDL_Event e{};e.type=SDL_EVENT_MOUSE_BUTTON_DOWN;e.button.button=SDL_BUTTON_LEFT;
        e.button.x=x*w/a.W;e.button.y=y*h/a.H;
        a.handle(e);e.type=SDL_EVENT_MOUSE_BUTTON_UP;a.handle(e);step();
    };
    auto key=[&](SDL_Scancode k){a.key(k,SDL_KMOD_NONE);step();};
    for(double spin:{-.998,0.,.56,.998}){
        Flight test(spin);
        double horizon=test.plunge.horizonTau(),end=test.plunge.duration();
        test.advanceProper(horizon*.75);
        require(std::abs(test.local.tau-.75*horizon)<1e-10,"Proper clock rate");
        test.advanceProper(.25*horizon);
        require(std::abs(test.local.r-orbit::horizon(spin))<1e-9,"Clock at the horizon");
        test.advanceProper((end-horizon)*.5);
        require(std::abs(test.local.tau-.5*(end+horizon))<1e-10,"Clock after horizon");
        test.advanceProper((end-horizon)*.5+4.5);
        require(std::abs(test.elapsed-test.local.tKS*test.scope.lapse()-4.5)<1e-9,"Telescope-only clock");
        test.advanceProper(100.);
        require(test.progress==1.&&test.local.r==test.plunge.stopRadius(),"Finite physical endpoint");
    }
    step();click(a.W-104,a.H-55);
    require(a.pane==Pane::Parameters,"Parameter button");
    click(a.W-110,178+29);require(a.sim.spin==0.,"Schwarzschild selector");
    click(a.W-160,318);require(a.sim.spin!=0.,"Spin slider");
    key(SDL_SCANCODE_ESCAPE);
    click(a.W*.5f-6,46);require(a.mode==Mode::Fall,"Fall tab");
    click(a.W*.73f,a.H-51);require(a.paused&&a.fall.progress>.68&&a.fall.distant.valid,"Plunge scrub and synchronization");
    click(75,130);require(a.sim.mass==10,"Mass selection");
    click(a.W-195,226);
    require(a.dualView()&&a.renderer.remote.display.w==a.width-a.width/2,"Dual telescope");
    require(a.active.width==a.width/2&&a.renderer.primary.display.w==a.width,"Two half-width sensors");
    key(SDL_SCANCODE_H);
    require(!a.hud&&a.dualView()&&a.active.shiftX==0,"Unobstructed split frame");
    key(SDL_SCANCODE_H);
    key(SDL_SCANCODE_T);require(!a.dualView(),"Return to inset");
    a.key(SDL_SCANCODE_L,SDL_KMOD_NONE);
    require(a.proper,"Proper clock toggle");
    a.key(SDL_SCANCODE_L,SDL_KMOD_NONE);
    auto before=a.fall.camera().fov;
    key(SDL_SCANCODE_P);
    click(a.W-90,407);require(!a.fall.autoLens&&std::abs(a.fall.camera().fov-before)<1.e-12,"Locking the lens");
    key(SDL_SCANCODE_ESCAPE);
    key(SDL_SCANCODE_3);require(a.mode==Mode::Lab,"Lab mode");
    click(a.center()-30,a.H*.48f);require(a.lab.x<0&&a.lab.y>0,"Probe selection");
    click(a.W-80,708);require(a.critical,"Analytic critical curve");
    key(SDL_SCANCODE_C);require(!a.critical,"Toggle critical curve");
    auto tab=[&](Instrument instrument){
        float sw=(a.railWidth()-39)/4;
        click(a.W-10-a.railWidth()+int(instrument)*(sw+3)+sw/2,126);
        require(a.lab.tab==instrument,"Lab tab");
    };
    tab(Instrument::Orbits);tab(Instrument::Spacetime);tab(Instrument::Echoes);
    float chartX=a.W-7-a.railWidth(),chartW=a.railWidth()-36;
    require(a.shown.emitter>0.&&a.renderer.curve.peak>0.,"Photometer");
    click(chartX+53+.25f*(chartW-76),275);
    require(a.paused&&std::abs(a.shown.emitterPhase-.5*pi)<1e-4,"Light curve scrub");
    click(chartX+.5f*chartW,185);
    require(std::abs(a.renderer.curve.at(a.shown.emitterPhase).total()/a.renderer.curve.peak-1)<1e-8,
        "Find brightest phase");
    click(chartX+chartW-20,665);require(!a.lab.dimDisc&&a.shown.background==1,"Emitter contrast");
    key(SDL_SCANCODE_V);require(a.sim.layer==Layer::Shift,"Change layer");
    // Exercise each export in an isolated, disposable directory.
    const auto exports=a.exports;
    auto id=std::chrono::steady_clock::now().time_since_epoch().count();
    auto scratch=fs::temp_directory_path()/("umbra-check-"+std::to_string(id));
    require(fs::create_directory(scratch),"Creating the capture test directory");
    a.exports=scratch;
    a.exportEcho();
    a.exportRay();
    a.exportFall();
    require(a.writing.valid(),"Starting the measurement export");
    a.writing.get();
    key(SDL_SCANCODE_F12);
    require(a.writing.valid(),"Starting the PNG worker");
    a.writing.get();
    bool png=false,csv=false,trajectory=false,echoes=false;
    for(const auto& f:fs::directory_iterator(scratch)){
        if(f.path().extension()==".png")png=f.file_size()>1024;
        if(f.path().extension()==".csv"){
            if(f.path().filename().u8string().find("Plunge-")==0){
                std::ifstream stream(f.path());
                Str row;int rows=0;
                while(std::getline(stream,row)){
                    require(std::count(row.begin(),row.end(),',')==24,"CSV columns");
                    int index=rows++-1;
                    if(index<0)continue;
                    std::istringstream input(row);
                    Str col[25];
                    for(auto& field:col)std::getline(input,field,',');
                    auto n=[&](int i){return std::stod(col[i]);};
                    if(index==680)require(col[1]=="horizon"&&n(4)==n(8),"CSV event horizon");
                    if(index==880)require(col[1]=="guard"&&n(5)==n(8),"CSV local limit");
                    if(index>880){
                        require(col[1]=="receiver_only","CSV final clock");
                        for(int i=6;i<=17;i++)require(col[i].empty(),"CSV undefined local state");
                    }else require(std::abs(n(15)+n(16)+n(17))<1.e-10*n(15),"CSV vacuum tidal trace");
                    require(n(22)>n(4)&&n(24)>0.,"CSV exterior signal");
                    double tg=orbit::massSeconds(n(2));
                    require(std::abs(n(21)+n(23)-n(19))<2.04e-8*tg,"CSV emission and reception time");
                }
                trajectory=rows==1002;
            }else if(f.path().filename().u8string().find("Light-")==0){
                std::ifstream stream(f.path());
                Str row;int rows=0;
                while(std::getline(stream,row)){
                    require(std::count(row.begin(),row.end(),',')==30,"Light curve CSV columns");
                    rows++;
                }
                echoes=rows==1+echo::samples*echo::orders;
            }else csv=f.file_size()>160;
        }
        fs::remove(f.path());
    }
    a.exports=exports;
    fs::remove(scratch);
    require(png&&csv&&trajectory&&echoes,"Screenshot and measurement exports");
    key(SDL_SCANCODE_1);key(SDL_SCANCODE_H);require(!a.hud,"Hide interface");key(SDL_SCANCODE_H);
    key(SDL_SCANCODE_F);require(a.manual,"Free flight");
    a.move({1.,.2,.3},.25);step();require(a.sim.view.r<40,"Free flight translation");
    key(SDL_SCANCODE_R);require(a.sim.view.r==40,"Recenter");
    a.preset(0);
    std::cout<<"Interaction tests passed.\n";
}
void benchmark(App& a,int n,const Str& name,bool present,const fs::path& file){
    std::vector<double> wall,kernel,shading;
    int utilSamples=0,peakDevice=0,peakApp=0,peakUtil=0;
    double util=0,minScale=100,avgScale=0;
    const bool fall=name=="fall",idle=name=="stationary"||name=="echo";
    const bool emitter=name=="echo"||name=="echo-motion";
    a.setMode(fall?Mode::Fall:emitter?Mode::Lab:Mode::Explore);a.paused=true;
    if(emitter){
        a.lab.tab=Instrument::Echoes;
        a.sim.disk=true;
    }
    auto base=a.sim;
    std::ofstream csv;
    if(!file.empty()){
        if(!file.parent_path().empty())fs::create_directories(file.parent_path());
        csv.open(file);if(!csv)throw std::runtime_error("Cannot open profile file.");
        csv<<"frame,width,height,ray_width,ray_height,frame_ms,integrator_ms,lighting_ms,gpu_percent,device_used_MiB,process_MiB,power_W,temperature_C\n";
    }
    double prev=0,elapsed=0;
    constexpr int warm=36;
    for(int i=-warm;i<n;i++){
        SDL_Event ev;
        while(SDL_PollEvent(&ev)){
            if(ev.type==SDL_EVENT_QUIT||ev.type==SDL_EVENT_WINDOW_CLOSE_REQUESTED||
                (ev.type==SDL_EVENT_KEY_DOWN&&ev.key.scancode==SDL_SCANCODE_ESCAPE))
                throw std::runtime_error("Benchmark interrupted.");
        }
        if(present){
            int w=0,h=0;
            SDL_GetWindowSizeInPixels(a.window,&w,&h);
            if(w>0&&h>0&&(w!=a.width||h!=a.height)){
                if(i>=0)throw std::runtime_error("The window changed size during measurement.");
                a.resize(w,h);
            }
        }
        if(i%12==0)a.renderer.sensors();
        double start=now();
        double t=std::max(0,i)/double(std::max(1,n-1));
        a.sim.time=emitter?t*orbit::period(clamp(a.lab.emitter,orbit::isco(base.spin),base.outer),base.spin):i*.1;
        if(fall)a.fall.seek(t*fallLimit);
        else if(!idle){
            a.sim.view.theta=(76+12*std::cos(t*2*pi))*rad;
            a.sim.view.r=base.view.r+6*std::sin(t*2*pi);
            a.sim.view.phi=t*1.8;
        }
        if(!idle)a.lastMove=a.total;
        a.update(prev*.001,true);
        if(!idle)a.renderer.primary.valid=false;
        a.draw();
        if(present){
            a.renderer.present();SDL_GL_SwapWindow(a.window);
        }
        glFinish();a.renderer.measure(true);
        double end=now();prev=1000.*(end-start);
        if(i<0)continue;
        elapsed+=prev;
        const auto& s=a.renderer.stats;
        const auto& card=a.renderer.hw;
        double trace=s.traced?s.traceMs:0.;
        wall.push_back(prev);kernel.push_back(trace);shading.push_back(s.shadeMs);
        double ratio=double(s.w)/a.localWidth();
        minScale=std::min(minScale,ratio);avgScale+=ratio;
        if(i%12==0&&card.gpu>=0){++utilSamples;util+=card.gpu;peakUtil=std::max(peakUtil,card.gpu);}
        peakDevice=std::max(peakDevice,card.used);peakApp=std::max(peakApp,card.appUsed);
        if(csv)csv<<i<<','<<a.width<<','<<a.height<<','<<s.w<<','<<s.h<<','<<prev<<','<<trace<<','<<s.shadeMs
              <<','<<card.gpu<<','<<card.used<<','<<card.appUsed<<','<<card.watts<<','<<card.temp<<'\n';
    }
    auto pct=[](std::vector<double>& v,double q){std::sort(v.begin(),v.end());return v[size_t((v.size()-1)*q)];};
    std::cout<<std::fixed<<std::setprecision(3)<<"Benchmark "<<name<<" / "<<(present?"display":"offscreen")
        <<" / "<<n<<" frames at "<<a.width<<" x "<<a.height<<"\n"
        <<"Mean "<<elapsed/n<<" ms  "<<1000.*n/elapsed<<" fps   p50 "<<pct(wall,.5)<<" ms   p95 "<<pct(wall,.95)
        <<" ms   p99 "<<pct(wall,.99)<<" ms\n"
        <<"Integration p50 "<<pct(kernel,.5)<<" ms  Lighting p50 "<<pct(shading,.5)
        <<" ms   Ray scale min/mean "<<minScale<<" / "<<avgScale/n<<"\n";
    if(utilSamples)std::cout<<"GPU load mean "<<util/utilSamples<<"% peak "<<peakUtil<<"%   VRAM peak "
        <<peakDevice<<" MiB device, "<<peakApp<<" MiB process\n";
    std::cout.flush();
}
}
