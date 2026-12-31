#include "checks.hpp"
#include <cstdio>
#include <iostream>
#include <fstream>
#include <iomanip>
#include <chrono>

namespace umbra {
namespace {
void require(bool value,const Str& reason){
    if(!value)throw std::runtime_error("Validation failed: "+reason);
}
struct Errors {
    int n=0,wrong=0,exhausted=0,nonfinite=0,large=0,hits[3]{};
    double sum=0,worst=0;
};
void compare(const std::vector<RayValue>& data,const Scan& s,Errors& e){
    auto view=s.view;
    auto cam=gr::camera(view.r,s.spin,view.theta,0.,view.rain);
    auto f=view.axes();
    for(int j=0;j<s.height;j++)for(int i=0;i<s.width;i++){
        auto& v=data[j*s.width+i];
        if(!(std::isfinite(v.x)&&std::isfinite(v.y)&&std::isfinite(v.z)&&std::isfinite(v.w)))++e.nonfinite;
        int kind=v.w>0?1:v.w<0?2:v.x<0?3:0;
        if(kind==3)++e.exhausted;
        if((i%4)!=j%4)continue;
        ++e.n;
        auto d=f.sight(((2.*i+1)/s.width-1)*s.aspect+s.shiftX,(2.*j+1)/s.height-1+s.shiftY);
        auto h=gr::trace(cam,{d.x,d.y,d.z},s.inner,s.outer,.018,2304);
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
        if(error>.01)++e.large;
        e.worst=std::max(e.worst,error);e.sum+=error;
    }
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
void verifyControls(App& a){
    auto step=[&]{a.update(.001,true);a.draw();};
    auto click=[&](float x,float y){
        SDL_Event e{};e.type=SDL_EVENT_MOUSE_BUTTON_DOWN;e.button.button=SDL_BUTTON_LEFT;e.button.x=x*a.px;e.button.y=y*a.px;
        a.handle(e);e.type=SDL_EVENT_MOUSE_BUTTON_UP;a.handle(e);step();
    };
    auto key=[&](SDL_Scancode k){a.key(k,SDL_KMOD_NONE);step();};
    step();click(a.W-104,a.H-55);
    require(a.pane==Pane::Parameters,"Parameter button");
    click(a.W-110,178+29);require(a.sim.spin==0.,"Schwarzschild selector");
    click(a.W-160,318);require(a.sim.spin!=0.,"Spin slider");
    key(SDL_SCANCODE_ESCAPE);
    click(a.W*.5f-6,46);require(a.mode==Mode::Fall,"Fall tab");
    click(a.W*.73f,a.H-51);require(a.paused&&a.fall.progress>.68&&a.fall.distant.valid,"Plunge scrub and synchronization");
    click(75,130);require(a.sim.mass==10,"Mass selection");
    auto before=a.fall.camera().fov;
    key(SDL_SCANCODE_P);
    click(a.W-90,407);require(!a.fall.autoLens&&std::abs(a.fall.camera().fov-before)<1.e-12,"Locking the lens");
    key(SDL_SCANCODE_ESCAPE);
    key(SDL_SCANCODE_3);require(a.mode==Mode::Lab,"Lab mode");
    click(a.center()-30,a.H*.48f);require(a.lab.x<0&&a.lab.y>0,"Probe selection");
    click(a.W-25-a.railWidth()*.5f,126);require(a.lab.tab==Instrument::Orbits,"Orbits tab");
    click(a.W-85,126);require(a.lab.tab==Instrument::Spacetime,"Spacetime tab");
    key(SDL_SCANCODE_V);require(a.sim.layer==Layer::Shift,"Change layer");
    // Exercise both export formats in an isolated, disposable directory.
    const auto exports=a.exports;
    auto id=std::chrono::steady_clock::now().time_since_epoch().count();
    auto scratch=fs::temp_directory_path()/("umbra-check-"+std::to_string(id));
    require(fs::create_directory(scratch),"Creating the capture test directory");
    a.exports=scratch;
    a.exportRay();
    key(SDL_SCANCODE_F12);
    require(a.writing.valid(),"Starting the PNG worker");
    a.writing.get();
    bool png=false,csv=false;
    for(const auto& f:fs::directory_iterator(scratch)){
        if(f.path().extension()==".png")png=f.file_size()>1024;
        if(f.path().extension()==".csv")csv=f.file_size()>160;
        fs::remove(f.path());
    }
    a.exports=exports;
    fs::remove(scratch);
    require(png&&csv,"Screenshot and ray exports");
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
    const bool fall=name=="fall",idle=name=="stationary";
    a.setMode(fall?Mode::Fall:Mode::Explore);a.paused=true;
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
        a.sim.time=i*.1;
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
        double ratio=double(s.w)/a.width;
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
