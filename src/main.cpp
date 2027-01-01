#include "app.hpp"
#include "checks.hpp"
#include <SDL3/SDL_main.h>
#include <png.h>
#include <chrono>
#include <charconv>
#include <iostream>
#include <cstdlib>
#include <array>
#include <thread>

namespace umbra {
namespace {
struct Options {
    bool moving=false,windowed=false,forceFull=false,portable=false,noHud=false,noDisk=false,surface=false,critical=false,compare=false,proper=false,stats=false,paused=false;
    bool validate=false,fullGrid=false,test=false,list=false,present=false,noVsync=false,scenarioSet=false;
    int w=0,h=0,frames=0,benchmark=0,display=-1,preset=0;
    Mode mode=Mode::Explore;
    Quality quality=Quality::Adaptive;
    Instrument tool=Instrument::Ray;
    Pane pane=Pane::None;
    Layer layer=Layer::Thermal;
    double progress=0,mass=-1,spin=-2,cameraR=-1,theta=-1,phi=361,fov=0,roll=360,yaw=0,time=0,outer=0,sky=-1,exposure=-10;
    fs::path capture,profile,gallery,track,lightCurve,trajectory;
    double gas=-1,height=-1,edd=-1,turbulence=-1,scatter=-1,palette=-1,corona=-1,shutter=0,flyby=-1;
    double emitter=8,rayX=-.31,rayY=.49;
    Str scenario="motion";
};
void usage(){
    std::cout<<R"(Umbra  •  native black hole simulator

  umbra [--windowed | --fullscreen] [--display N] [--size 1600x900]
        [--portable] [--no-vsync] [--quality adaptive|native|precision]
        [--mode explore|fall|lab] [--progress 0..1] [--compare] [--proper-clock]
        [--lab ray|orbit|time|echo] [--ray X Y] [--ray-csv FILE] [--emitter M] [--echo-csv FILE]
        [--preset 0..8] [--mass SOLAR] [--spin -0.998..0.998] [--radius M]
        [--theta DEG] [--phi DEG] [--roll DEG] [--fov DEG] [--yaw DEG]
        [--time M] [--outer M] [--no-disc] [--sky GAIN] [--ev STOPS]
        [--gas 0..3 | --surface] [--corona 0..2] [--height 0..2] [--edd 0.001..0.30] [--turbulence 0..2] [--scatter 0..1] [--palette 2300..9000]
        [--flyby SEC] [--shutter M] [--layer thermal|shift|temperature|order|delay|visible] [--critical] [--stats] [--paused]
        [--capture IMAGE.png] [--moving-capture] [--clean] [--frames N] [--list-displays]
        [--validate] [--validate-4k] [--test-controls] [--gallery DIRECTORY] [--fall-csv FILE]
        [--benchmark N] [--scenario motion|stationary|transitions|flyby|fall|echo|echo-motion] [--profile FILE.csv]
        [--present]

Controls are available in the app with F1. A capture or benchmark creates a
hidden native OpenGL context unless --present is supplied.
)";
}
Options parse(int argc,char** argv){
    Options o;
    for(int i=1;i<argc;++i){
        Str arg=argv[i];
        auto next=[&]()->Str{
            if(i+1==argc)throw std::runtime_error("Missing value after "+arg);
            return argv[++i];
        };
        auto number=[&](double low,double high){
            Str s=next();size_t end=0;double x;
            try{x=std::stod(s,&end);}catch(const std::exception&){throw std::runtime_error("Expected a number for "+arg);}
            if(end!=s.size()||!(x>=low&&x<=high))throw std::runtime_error("Out of range for "+arg);
            return x;
        };
        auto integer=[&](int low,int high){
            Str s=next();int value=0;
            const auto end=s.data()+s.size();
            auto r=std::from_chars(s.data(),end,value);
            if(r.ec!=std::errc{}||r.ptr!=end||value<low||value>high)
                throw std::runtime_error("Expected an integer from "+std::to_string(low)+" to "+std::to_string(high)+" for "+arg);
            return value;
        };
        auto index=[&](std::initializer_list<SV> list){
            Str value=next();int n=0;
            for(auto item:list){if(item==value)return n;++n;}
            throw std::runtime_error("Unknown value for "+arg);
        };
        if(arg=="--help"||arg=="-h"){usage();std::exit(0);}
        else if(arg=="--windowed")o.windowed=true;
        else if(arg=="--fullscreen")o.forceFull=true;
        else if(arg=="--portable")o.portable=true;
        else if(arg=="--moving-capture")o.moving=true;
        else if(arg=="--clean")o.noHud=true;
        else if(arg=="--no-disc")o.noDisk=true;
        else if(arg=="--surface")o.surface=true;
        else if(arg=="--paused")o.paused=true;
        else if(arg=="--proper-clock"){o.mode=Mode::Fall;o.proper=true;}
        else if(arg=="--compare"){o.mode=Mode::Fall;o.compare=true;}
        else if(arg=="--critical")o.critical=true;
        else if(arg=="--stats")o.stats=true;
        else if(arg=="--present")o.present=true;
        else if(arg=="--no-vsync")o.noVsync=true;
        else if(arg=="--validate")o.validate=true;
        else if(arg=="--validate-4k"){o.validate=true;o.fullGrid=true;}
        else if(arg=="--test-controls")o.test=true;
        else if(arg=="--list-displays")o.list=true;
        else if(arg=="--quality")o.quality=Quality(index({"adaptive","native","precision"}));
        else if(arg=="--mode")o.mode=Mode(index({"explore","fall","lab"}));
        else if(arg=="--lab"){o.mode=Mode::Lab;o.tool=Instrument(index({"ray","orbit","time","echo"}));}
        else if(arg=="--ray"){
            o.mode=Mode::Lab;o.tool=Instrument::Ray;
            o.rayX=number(-50,50);o.rayY=number(-1,1);
        }
        else if(arg=="--emitter"){o.mode=Mode::Lab;o.tool=Instrument::Echoes;o.emitter=number(1,100);}
        else if(arg=="--ray-csv"){o.mode=Mode::Lab;o.tool=Instrument::Ray;o.trajectory=fs::u8path(next());}
        else if(arg=="--echo-csv"){o.mode=Mode::Lab;o.tool=Instrument::Echoes;o.lightCurve=fs::u8path(next());}
        else if(arg=="--panel")o.pane=Pane(index({"none","parameters","settings","presets","playback","help","layers"}));
        else if(arg=="--layer")o.layer=Layer(index({"thermal","shift","temperature","order","delay","visible"}));
        else if(arg=="--size"){
            auto size=next();
            const auto end=size.data()+size.size();
            auto rw=std::from_chars(size.data(),end,o.w);
            if(rw.ec!=std::errc{}||rw.ptr==end||*rw.ptr!='x')
                throw std::runtime_error("Expected a pixel size like 3840x2160.");
            auto rh=std::from_chars(rw.ptr+1,end,o.h);
            if(rh.ec!=std::errc{}||rh.ptr!=end||o.w<320||o.h<180||o.w>8192||o.h>8192||size_t(o.w)*o.h>36000000)
                throw std::runtime_error("Expected a pixel size like 3840x2160.");
        }
        else if(arg=="--display")o.display=integer(0,1000);
        else if(arg=="--frames")o.frames=integer(1,10000000);
        else if(arg=="--benchmark")o.benchmark=integer(1,1000000);
        else if(arg=="--scenario"){
            o.scenarioSet=true;o.scenario=next();
            if(o.scenario!="fall"&&o.scenario!="motion"&&o.scenario!="stationary"&&
               o.scenario!="echo"&&o.scenario!="echo-motion"&&o.scenario!="transitions"&&o.scenario!="flyby")throw std::runtime_error("Unknown benchmark scenario.");
        }
        else if(arg=="--profile")o.profile=fs::u8path(next());
        else if(arg=="--fall-csv")o.track=fs::u8path(next());
        else if(arg=="--capture")o.capture=fs::u8path(next());
        else if(arg=="--gallery")o.gallery=fs::u8path(next());
        else if(arg=="--preset")o.preset=integer(0,8);
        else if(arg=="--mass")o.mass=number(3,1e10);
        else if(arg=="--spin")o.spin=number(-.998,.998);
        else if(arg=="--progress")o.progress=number(0,1);
        else if(arg=="--theta")o.theta=number(0,180);
        else if(arg=="--phi")o.phi=number(-360,360);
        else if(arg=="--yaw")o.yaw=number(-360,360);
        else if(arg=="--roll")o.roll=number(-180,180);
        else if(arg=="--radius")o.cameraR=number(.01,250);
        else if(arg=="--fov")o.fov=number(6,245);
        else if(arg=="--time")o.time=number(-1e6,1e6);
        else if(arg=="--outer")o.outer=number(12,100);
        else if(arg=="--flyby")o.flyby=number(0,1.e6);
        else if(arg=="--shutter")o.shutter=number(0,1);
        else if(arg=="--gas")o.gas=number(0,3);
        else if(arg=="--corona")o.corona=number(0,2);
        else if(arg=="--height")o.height=number(0,2);
        else if(arg=="--edd")o.edd=number(.001,.3);
        else if(arg=="--turbulence")o.turbulence=number(0,2);
        else if(arg=="--scatter")o.scatter=number(0,1);
        else if(arg=="--palette")o.palette=number(2300,9000);
        else if(arg=="--sky")o.sky=number(0,5);
        else if(arg=="--ev")o.exposure=number(-6,4);
        else throw std::runtime_error("Unknown argument "+arg);
    }
    if(o.gas>=0&&o.surface)throw std::runtime_error("Choose either --gas or --surface.");
    if(!o.lightCurve.empty()&&(o.mode!=Mode::Lab||o.tool!=Instrument::Echoes||o.benchmark||o.noDisk))
        throw std::runtime_error("Choose Echoes with an emitting disc to export a light curve.");
    if(!o.trajectory.empty()&&(o.mode!=Mode::Lab||o.tool!=Instrument::Ray||o.benchmark))
        throw std::runtime_error("Choose the photon inspector to export a trajectory.");
    if(o.mode==Mode::Fall&&!o.scenarioSet)o.scenario="fall";
    if(o.mode==Mode::Lab&&o.tool==Instrument::Echoes&&!o.scenarioSet)o.scenario="echo";
    return o;
}
fs::path resourceRoot(){
    auto base=SDL_GetBasePath();
    if(!base)throw std::runtime_error(SDL_GetError());
    auto path=fs::u8path(base).lexically_normal();
    if(!path.has_filename())path=path.parent_path();
    for(int n=0;n<4;n++){
        if(fs::exists(path/"shaders"/"radiance.frag")&&fs::exists(path/"assets"/"fonts"))return path;
        path=path.parent_path();
    }
    throw std::runtime_error("Umbra needs its shaders and assets directories beside the executable or in the project root.");
}
void icon(SDL_Window* w){
    fs::path p=root/"assets"/"umbra.png";
    if(!fs::exists(p))return;
    auto data=readFile(p);
    png_image image{};image.version=PNG_IMAGE_VERSION;
    if(!png_image_begin_read_from_memory(&image,data.data(),data.size()))return;
    image.format=PNG_FORMAT_RGBA;
    std::vector<unsigned char> bytes(PNG_IMAGE_SIZE(image));
    if(png_image_finish_read(&image,nullptr,bytes.data(),0,nullptr)){
        SDL_Surface* s=SDL_CreateSurfaceFrom(int(image.width),int(image.height),SDL_PIXELFORMAT_RGBA32,bytes.data(),int(image.width)*4);
        if(s){SDL_SetWindowIcon(w,s);SDL_DestroySurface(s);}
    }
    png_image_free(&image);
}
struct Platform {
    SDL_Window* w=nullptr;
    SDL_GLContext gl=nullptr;
    bool full=false;
    SDL_DisplayID screen=0;
    void init(const Options& o,bool hidden){
        SDL_SetAppMetadata("Umbra","1.2.0","app.umbra.black-hole-sim");
        if(!SDL_Init(SDL_INIT_VIDEO))throw std::runtime_error(SDL_GetError());
        int n=0;auto displays=SDL_GetDisplays(&n);screen=SDL_GetPrimaryDisplay();bool native4K=false;
        if(!displays||!n)throw std::runtime_error("No connected display.");
        if(o.display>=n)throw std::runtime_error("Display not connected. Run with --list-displays.");
        for(int i=0;i<n;i++){
            const auto* mode=SDL_GetDesktopDisplayMode(displays[i]);
            if(!mode)continue;
            int wid=int(std::lround(mode->w*mode->pixel_density));
            int hei=int(std::lround(mode->h*mode->pixel_density));
            bool target=wid==3840&&hei==2160;
            if(o.list)std::cout<<i<<"  "<<SDL_GetDisplayName(displays[i])<<"  "<<wid<<" × "<<hei<<"  "<<mode->refresh_rate<<" Hz\n";
            if(o.display==i||(o.display<0&&target&&!native4K)){screen=displays[i];native4K=target;}
        }
        SDL_free(displays);
        if(o.list)return;
        root=resourceRoot();
        SDL_GL_SetAttribute(SDL_GL_CONTEXT_MAJOR_VERSION,4);SDL_GL_SetAttribute(SDL_GL_CONTEXT_MINOR_VERSION,1);
        SDL_GL_SetAttribute(SDL_GL_CONTEXT_PROFILE_MASK,SDL_GL_CONTEXT_PROFILE_CORE);
        SDL_GL_SetAttribute(SDL_GL_CONTEXT_FLAGS,SDL_GL_CONTEXT_FORWARD_COMPATIBLE_FLAG);
        SDL_GL_SetAttribute(SDL_GL_DOUBLEBUFFER,1);
        SDL_GL_SetAttribute(SDL_GL_DEPTH_SIZE,0);SDL_GL_SetAttribute(SDL_GL_STENCIL_SIZE,0);
        SDL_GL_SetAttribute(SDL_GL_RED_SIZE,8);SDL_GL_SetAttribute(SDL_GL_GREEN_SIZE,8);SDL_GL_SetAttribute(SDL_GL_BLUE_SIZE,8);
        full=!hidden&&(o.forceFull||(!o.windowed&&native4K&&(!o.w||(o.w==3840&&o.h==2160))));
        SDL_Rect work{};SDL_GetDisplayUsableBounds(screen,&work);
        int width=hidden?640:o.w?o.w:std::min(1540,std::max(900,int(work.w*.86)));
        int height=hidden?360:o.h?o.h:std::min(width*9/16,std::max(570,int(work.h*.85)));
        int pos=SDL_WINDOWPOS_CENTERED_DISPLAY(screen);
        auto props=SDL_CreateProperties();
        SDL_SetStringProperty(props,SDL_PROP_WINDOW_CREATE_TITLE_STRING,"Umbra  —  Black Hole Simulator");
        SDL_SetNumberProperty(props,SDL_PROP_WINDOW_CREATE_X_NUMBER,pos);
        SDL_SetNumberProperty(props,SDL_PROP_WINDOW_CREATE_Y_NUMBER,pos);
        SDL_SetNumberProperty(props,SDL_PROP_WINDOW_CREATE_WIDTH_NUMBER,width);
        SDL_SetNumberProperty(props,SDL_PROP_WINDOW_CREATE_HEIGHT_NUMBER,height);
        SDL_SetBooleanProperty(props,SDL_PROP_WINDOW_CREATE_OPENGL_BOOLEAN,true);
        SDL_SetBooleanProperty(props,SDL_PROP_WINDOW_CREATE_HIGH_PIXEL_DENSITY_BOOLEAN,true);
        SDL_SetBooleanProperty(props,SDL_PROP_WINDOW_CREATE_RESIZABLE_BOOLEAN,true);
        SDL_SetBooleanProperty(props,SDL_PROP_WINDOW_CREATE_HIDDEN_BOOLEAN,true);
        w=SDL_CreateWindowWithProperties(props);SDL_DestroyProperties(props);
        if(!w)throw std::runtime_error(SDL_GetError());
        if(!hidden){
            SDL_SetWindowMinimumSize(w,910,550);icon(w);
            if(full){
                SDL_SetWindowPosition(w,pos,pos);
                SDL_SetWindowFullscreen(w,true);
            }
            SDL_ShowWindow(w);SDL_SyncWindow(w);
        }
        gl=SDL_GL_CreateContext(w);
        if(!gl)throw std::runtime_error(Str("An OpenGL 4.1 core device is required. ")+SDL_GetError());
        loadGL();
        SDL_GL_SetSwapInterval(o.noVsync||hidden?0:1);
    }
    ~Platform(){
        if(gl)SDL_GL_DestroyContext(gl);
        if(w)SDL_DestroyWindow(w);
        SDL_Quit();
    }
};
void apply(App& a,const Options& o){
    a.preset(o.preset);
    auto& s=a.sim;
    // Keep published detector coordinates reproducible. All explicit
    // camera and system overrides below still take precedence.
    if(o.mode!=Mode::Explore&&!o.preset){
        s.sky=1.07;s.turbulence=1.31;s.paletteK=3940;s.optics=.29;
        s.outer=o.mode==Mode::Lab?26.5:28.6;
        if(o.mode==Mode::Lab){s.spin=.56;s.view=View{};}
    }
    if(o.mass>0)s.mass=o.mass;
    if(o.spin>-2)s.spin=o.spin;
    if(o.outer>0)s.outer=o.outer;
    if(o.cameraR>0)s.view.r=o.cameraR;
    if(o.theta>=0)s.view.theta=clamp(o.theta*rad,.002,pi-.002);
    if(o.noDisk){s.disk=false;s.corona=0;}
    if(o.phi<=360)s.view.phi=o.phi*rad;
    if(o.sky>=0)s.sky=o.sky;
    if(o.corona>=0)s.corona=o.corona;
    if(o.gas>=0)s.gas=o.gas;
    if(o.surface)s.atmosphere=false;
    if(o.height>=0)s.heightScale=o.height;
    if(o.edd>0)s.edd=o.edd;
    if(o.turbulence>=0)s.turbulence=o.turbulence;
    if(o.scatter>=0)s.optics=o.scatter;
    if(o.palette>0)s.paletteK=o.palette;
    s.time=o.time;s.shutter=o.shutter;
    a.setMode(o.mode);
    if(o.exposure>=-6)s.exposure=o.exposure;
    if(o.mode==Mode::Fall){a.fall=Flight(s.spin);a.fall.seek(o.progress);}
    auto& view=o.mode==Mode::Fall?a.fall.look:s.view;
    if(o.fov>0){view.fov=(o.mode==Mode::Fall?clamp(o.fov,34.,245.):std::min(125.,o.fov))*rad;a.fall.autoLens=false;}
    view.yaw=o.yaw*rad;
    if(o.roll<360)view.roll=o.roll*rad;
    if(o.flyby>=0)a.toggleFlyby(o.flyby);
    s.layer=o.layer;a.lab.tab=o.tool;a.quality=o.quality;
    a.lab.x=o.rayX;a.lab.y=o.rayY;a.lab.emitter=o.emitter;
    a.hud=!o.noHud;a.perf=o.stats;a.critical=o.critical;a.compare=o.compare;a.proper=o.proper;a.paused=o.paused;a.pane=o.pane;
    a.lastMove=-1;a.toastEnd=0;
}
void gallery(App& a,const fs::path& path){
    a.captureReady=true;
    auto take=[&](Str name){
        a.update(0,true);a.draw();
        savePNG(path/(name+".png"),a.renderer.primary.display);
        std::cout<<"Rendered "<<name<<"\n";
    };
    a.setMode(Mode::Explore);a.hud=true;a.pane=Pane::None;
    take("explore");
    a.pane=Pane::Parameters;take("parameters");a.pane=Pane::Settings;take("settings");
    a.pane=Pane::Help;take("help");a.pane=Pane::None;
    a.setMode(Mode::Fall);
    for(auto sample:{.0,.55,.68,.78,.934}){
        a.fall.seek(sample);take("fall-"+std::to_string(int(std::round(sample*100))));
    }
    a.fall.seek(.68);a.compare=true;take("comparison");a.compare=false;
    a.setMode(Mode::Lab);
    for(int j=0;j<4;j++){
        a.lab.tab=Instrument(j);take(Str("lab-")+std::to_string(j));
    }
    a.sim.layer=Layer::Shift;a.lab.tab=Instrument::Ray;take("shift");
    a.sim.layer=Layer::Order;a.critical=true;take("critical");
    a.critical=false;a.sim.layer=Layer::Visible;take("visible");
}
int run(int argc,char** argv){
    Options o=parse(argc,argv);
    const bool automated=o.benchmark||o.validate||o.test||!o.capture.empty()||!o.gallery.empty()
                         ||!o.lightCurve.empty()||!o.trajectory.empty();
    if(!o.track.empty()){
        Scene s=presetScene(o.preset);
        if(o.mode==Mode::Lab&&!o.preset)s.spin=.56;
        writePlungeCSV(o.track,o.spin>-2?o.spin:s.spin,o.mass>0?o.mass:s.mass);
        std::cout<<"Exported "<<o.track.filename().u8string()<<"\n";
        if(!automated&&!o.list&&!o.frames&&!o.present)return 0;
    }
    bool hidden=automated&&!o.present;
    Platform platform;platform.init(o,hidden);
    if(o.list)return 0;
    App app(platform.w,!o.portable,hidden);
    app.full=platform.full;app.vsync=!o.noVsync;
    auto size=[&]{
        int w=0,h=0;
        if(hidden){w=o.w?o.w:o.benchmark?3840:1600;h=o.h?o.h:o.benchmark?2160:900;}
        else SDL_GetWindowSizeInPixels(platform.w,&w,&h);
        if(w<=0||h<=0)return false;
        if(app.width!=w||app.height!=h){
            app.resize(w,h);
            std::cout<<"Framebuffer  "<<w<<" × "<<h<<"  /  "<<SDL_GetCurrentVideoDriver()<<"\n";
        }
        return true;
    };
    size();
    if(automated&&o.present){
        // A Wayland output's preferred fractional scale can arrive only
        // after the first committed surface. Let the compositor configure it.
        for(int i=0;i<5;i++){
            SDL_PumpEvents();size();
            app.update(0,true);app.draw();app.renderer.present();SDL_GL_SwapWindow(platform.w);
        }
        SDL_PumpEvents();size();
    }
    if(o.validate)validate(app);
    if(o.fullGrid)validate4K(app);
    if(o.test)verifyControls(app);
    apply(app,o);
    if(o.benchmark)benchmark(app,o.benchmark,o.scenario,!hidden,o.profile);
    if(!o.capture.empty()||!o.lightCurve.empty()||!o.trajectory.empty()){
        app.captureReady=true;app.mobileCapture=o.moving;
        app.update(0,true);app.draw();
        std::cout<<"Traced "<<app.active.width<<" x "<<app.active.height<<", step "<<app.active.step
                 <<", edge divisions "<<app.active.refine<<", disc taps "<<app.renderer.stats.samples<<"\n";
        if(!hidden){app.renderer.present();SDL_GL_SwapWindow(platform.w);}
        if(!o.lightCurve.empty())writeEchoCSV(o.lightCurve,app.shown,app.active,app.renderer);
        if(!o.trajectory.empty())writePhotonCSV(o.trajectory,app.shown,app.lab.x,app.lab.y);
        if(!o.capture.empty()){
            savePNG(o.capture,app.renderer.primary.display);
            std::cout<<"Captured "<<o.capture.filename().u8string()<<"\n";
        }
    }
    if(!o.gallery.empty())gallery(app,o.gallery);
    if(automated)return 0;
    double last=double(SDL_GetPerformanceCounter())/SDL_GetPerformanceFrequency();
    int frame=0;
    while(app.running){
        SDL_Event e;
        while(SDL_PollEvent(&e))app.handle(e);
        if(!app.running)break;
        if((SDL_GetWindowFlags(platform.w)&SDL_WINDOW_MINIMIZED)||!size()){
            if(SDL_WaitEventTimeout(&e,180))app.handle(e);
            continue;
        }
        double now=double(SDL_GetPerformanceCounter())/SDL_GetPerformanceFrequency();
        app.update(frame?now-last:0,frame==0);last=now;
        app.draw();app.renderer.present();
        if(!SDL_GL_SwapWindow(platform.w))throw std::runtime_error(SDL_GetError());
        frame++;
        if(o.frames&&frame>=o.frames)break;
        const bool refining=app.renderer.still.valid&&!app.renderer.still.ready;
        if(app.paused&&!refining&&!app.autoOrbit&&app.drag==Drag::None&&app.total-app.lastMove>.4&&
             std::abs(app.slide-app.reserved())<.1){
            if(SDL_WaitEventTimeout(&e,24))app.handle(e);
        }
    }
    return 0;
}
}
}
int main(int argc,char** argv){
    try{return umbra::run(argc,argv);}
    catch(const std::exception& e){
        std::cerr<<"Umbra: "<<e.what()<<"\n";
        if(argc==1)SDL_ShowSimpleMessageBox(SDL_MESSAGEBOX_ERROR,"Umbra",e.what(),nullptr);
        return 1;
    }
}
