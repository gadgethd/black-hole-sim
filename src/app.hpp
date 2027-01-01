#pragma once
#include "canvas.hpp"
#include "flyby.hpp"
#include "render.hpp"
#include "orbit.hpp"
#include "telescope.hpp"
#include <array>
#include <deque>
#include <future>
#include <memory>

namespace umbra {
enum class Mode { Explore,Fall,Lab };
enum class Pane { None,Parameters,Settings,Presets,Playback,Help,Layers };
enum class Instrument { Ray,Orbits,Spacetime,Echoes };
enum class Drag { None,Orbit,Look,Scrub,Probe };
inline constexpr double fallHorizon=.68,fallLimit=.88;
inline constexpr double rates[]={.1,.25,.5,1,2,4,8,16,32,64};
inline constexpr double speeds[]={.1,.25,.5,1,2,4};
struct Flight {
    static constexpr double r0=12,polar=76*rad;
    orbit::Plunge plunge;
    orbit::Telescope scope;
    orbit::FallState local{};
    orbit::TelescopeFrame distant{};
    double progress=0,elapsed=0,clockRate=1;
    View look;
    bool autoLens=true;
    explicit Flight(double a):plunge(r0,a,polar),scope(plunge){
        look.stereo=true;look.rain=true;look.roll=0;look.fov=88*rad;
        seek(0);
    }
    void seek(double p);
    double tail() const;
    void advanceProper(double durationM);
    View camera() const;
};
struct Readout {
    double fps=0,frameMs=0,ray=0,light=0;
    double window=0,cost=0;
    int samples=0,late=0,over=0;
    float scale=1;
    int frames=0;
    std::deque<float> times;
    double elapsed=0;
    void tick(double dt,const RenderStats& stats,Quality q,bool motion);
};
struct Inspector {
    Instrument tab=Instrument::Ray;
    double angle=.68,elevation=.57,radius=8,lightRadius=3.8;
    int dir=1;
    double x=-.31,y=.49;
    bool fan=true,expand=false;
    double emitter=8;
    bool dimDisc=true;
};
struct Hot {
    Rect box;
    Str tip;
    std::function<void(float,float)> action;
    bool drag=false;
};
struct App {
    SDL_Window* window;
    Render renderer;
    Canvas ui;
    Scene sim,shown;
    Flyby flyby;
    Flight fall;
    Readout read;
    Inspector lab;
    Scan active{};
    Mode mode=Mode::Explore;
    std::array<double,3> cameraExposure{};
    Pane pane=Pane::None;
    Quality quality=Quality::Adaptive;
    bool running=true,paused=false,hud=true,autoOrbit=false,manual=false,grid=false,perf=false,critical=false,compare=false,proper=false;
    bool captureReady=false, mobileCapture=false;
    bool vsync=true,follow=true,full=false,save=false,saveUi=false,hidden=false;
    int rate=5,speed=3;
    int width=0,height=0,mouseButton=0;
    float W=0,H=0,px=1;
    double total=0,delta=0,slide=0,lastMove=-10,hoveredAt=0,toastEnd=0,lastSensor=-1;
    Str toast;
    Point mouse{-100,-100},initial{},prev{};
    Drag drag=Drag::None;
    std::vector<Hot> areas;
    std::function<void(float,float)> scrub;
    SDL_Cursor* hand=nullptr;
    SDL_Cursor* crosshair=nullptr;
    fs::path exports;
    std::future<void> writing;
    App(SDL_Window* window,bool allowCuda,bool hidden);
    ~App();
    void resize(int w,int h);
    void update(double dt,bool instant=false);
    void draw();
    void compose();
    void handle(const SDL_Event& e);
    void key(SDL_Scancode k,SDL_Keymod mods);
    void turn(float dx,float dy);
    void move(V dir,double dt);
    void setMode(Mode target);
    void preset(int n);
    void resetView();
    void togglePause();
    void toggleFlyby(double start=0);
    void toggleFullscreen();
    void hint(Str message);
    void probe(Point p);
    void setPane(Pane v){if(v==Pane::Parameters)flyby.active=false;pane=pane==v?Pane::None:v;}
    float railWidth()const;
    float reserved()const;
    float center() const{return (W-float(slide))*.5f;}
    Str clockLabel()const;
    void saveFrame(bool withHud);
    void exportRay();
    void exportFall();
    void exportEcho();
    bool hover(Rect b)const{return !hidden&&b.has(mouse)&&drag==Drag::None;}
    void hot(Rect b,Str tip,std::function<void()> click);
    void grab(Rect b,Str tip,std::function<void(float,float)> action);
    void shield(Rect b);
    void panel(Rect b,float radius=18);
    void tool(Rect b,Icon icon,Str tip,std::function<void()> fn,bool active=false,bool bg=true,float size=20);
    void button(Rect b,SV label,Icon icon,std::function<void()> fn,bool active=false,Str tip={});
    void switcher(Rect b,SV label,bool state,std::function<void()> fn,Str tip={});
    void slider(Rect b,SV label,SV value,double p,std::function<void(double)> fn,Str tip={},bool signedTrack=false);
    void setting(float x,float y,float w,SV name,SV value,Color c=palette::white);
    void tag(float x,float y,SV label,Color c=palette::aqua);
    void section(float x,float y,SV label);
    void transport(float x,float y);
    void header();
    void explore();
    void falling();
    View fallCamera() const;
    bool dualView() const {return mode==Mode::Fall&&compare;}
    int localWidth() const {return dualView()?width/2:width;}
    double telescopeZoom() const {return dualView()?std::max(1.,2.64*height/width):1.;}
    void laboratory();
    void criticalCurve();
    void rayPlot(Rect box);
    void orbitPlot(Rect box);
    void spacetimePlot(Rect box);
    void echoPlot(Rect box);
    void parameters();
    void preferences();
    void presets();
    void help();
    void playback();
    void layers();
    void diagnostics();
    void legend();
};
Scene presetScene(int n);
void writePlungeCSV(const fs::path& file,double spin,double mass);
void writePhotonCSV(const fs::path& file,const Scene& scene,double x,double y);
void writeEchoCSV(const fs::path& file,const Scene& scene,const Scan& scan,const Render& detector);
Str massLabel(double m);
Str durationLabel(double s,int precision=2);
Str units(double x,int digits=2);
Str scientific(double x,int digits=2);
Str lengthLabel(double km);
inline Str modelName(double a){return a==0?"Schwarzschild":"Kerr";}
inline Str massClass(double m){return m<100?"Stellar mass":m<1.e5?"Intermediate mass":"Supermassive";}
inline Point screenCoords(Point p,float h,float center){return {(p.x-center)*2/h,1-2*p.y/h};}
inline constexpr const char* layersText[]={"Thermal","Frequency shift","Temperature","Image order","Light travel time","Visible light"};
}
