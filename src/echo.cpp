#include "app.hpp"
#include <chrono>
#include <iomanip>

namespace umbra {
using namespace palette;
namespace {
constexpr Color bands[]={aqua,warm,Color(0xc4afff)};
constexpr const char* names[]={"Direct","Order 1","Order 2+"};

double turn(double phase){return phase/(2*pi)-std::floor(phase/(2*pi));}

void seekPhase(App& a,double u){
    // Select the closest phase-equivalent instant at a fixed position.
    // Pointer events can arrive several times before the next exposure.
    if(!(a.shown.emitter>0.))return;
    double omega=orbit::omega(a.shown.emitter,a.shown.spin);
    double phi=echo::phase0+omega*a.sim.time-a.sim.view.phi;
    a.sim.time+=wrapped(u*2*pi-phi)/omega;
    a.paused=true;a.autoOrbit=false;
}
void jumpToPeak(App& a,int order){
    int index=-1;
    double peak=0;
    for(int k=0;k<echo::samples;k++){
        const auto& v=a.renderer.curve.data[k];
        double flux=order<0?v.total():v.image[order].flux;
        if(flux>peak){peak=flux;index=k;}
    }
    if(index>=0)seekPhase(a,double(index)/echo::samples);
    else a.hint("No light from this order reaches the sensor");
}
void lightCurve(App& a,Rect b){
    const auto& c=a.renderer.curve;
    auto& ui=a.ui;
    double phase=turn(a.shown.emitterPhase);
    ui.box(b,11,Color(0x060a10));ui.outline(b,11,line,.9f);
    ui.text("Flux / peak",b.x+14,b.y+20,13.5f,white,Medium);
    ui.text(fmt("%.1f°",360*phase),b.r()-14,b.y+20,13,aqua,Mono,Right);
    Rect g{b.x+53,b.y+46,b.w-76,b.h-77};
    for(int i=0;i<=4;i++){
        float x=g.x+i*g.w*.25f;
        ui.line(x,g.y,x,g.b(),.8f,line);
        ui.text(fmt("%d°",i*90),x,g.b()+15,10.6f,muted,Mono,Center);
    }
    const char* ticks[]={"1","0.1","0.01","0.001","0.0001"};
    for(int j=0;j<=4;j++){
        float y=g.y+g.h*j*.25f;
        ui.line(g.x,y,g.r(),y,.9f,line);
        ui.text(ticks[j],g.x-7,y,10.4f,muted,Mono,Right);
    }
    if(c.peak>0.){
        auto point=[&](double u,double signal){
            float y=float(-.25*std::log10(clamp(signal/c.peak,1.e-4,1.)));
            return Point{g.x+g.w*float(u),g.y+g.h*y};
        };
        float x=g.x+g.w*float(phase);
        ui.line(x,g.y-4,x,g.b()+3,1.1f,white.fade(.68f));
        auto now=c.at(a.shown.emitterPhase);
        for(int j=-1;j<echo::orders;j++){
            auto value=[&](const echo::Sample& s){return j<0?s.total():s.image[j].flux;};
            Color col=j<0?white:bands[j];
            Point prev{};
            for(int k=0;k<=echo::samples;k++){
                auto q=point(double(k)/echo::samples,value(c.data[k%echo::samples]));
                if(k&&(prev.y<g.b()||q.y<g.b()))ui.line(prev,q,j<0?1.9f:1.25f,col);
                prev=q;
            }
            auto q=point(phase,value(now));
            if(q.y<g.b()){ui.dot(q,4.4f,ink);ui.dot(q,2.7f,col);}
        }
    }else{
        ui.text("No emitter rays in view",g.mid(),13,secondary,Medium);
    }
    a.grab(b,"Bolometric flux by image order  ·  Drag to set phase",[&a,g](float x,float){
        seekPhase(a,clamp(double(x-g.x)/g.w,0.,1.));
    });
    Rect jump{b.cx()-37,b.y+7,74,26};
    ui.box(jump,8,a.hover(jump)?Color(0x2f4756):Color(0x162632));
    ui.text("Find peak",jump.mid(),12,aqua,Medium);
    a.hot(jump,"Pause at the brightest point of this cycle",[&a]{jumpToPeak(a,-1);});
}
}
void App::echoPlot(Rect b){
    float x=b.x,y=b.y,w=b.w;
    if(!shown.disk){
        ui.text("Orbiting emitter",x,y+24,18,white,Medium);
        ui.text("The source lies on the accretion disc.",x,y+60,14,secondary);
        button({x,y+89,w,41},"Enable disc",Icon::Orbit,[this]{sim.disk=true;});
        return;
    }
    lightCurve(*this,{x,y,w,205});
    double r=shown.emitter,lo=orbit::isco(shown.spin),tg=orbit::massSeconds(shown.mass);
    slider({x,y+225,w,43},"Emitter radius",fmt("%.3f M",r),std::log(r/lo)/std::log(shown.outer/lo),
        [this,lo](double u){
            // Keep the selected phase fixed when changing the orbital radius.
            lab.emitter=lo*std::pow(sim.outer/lo,u);
            double phase=shown.emitterPhase+sim.view.phi-echo::phase0;
            double omega=orbit::omega(lab.emitter,sim.spin);
            sim.time+=wrapped(phase-omega*sim.time)/omega;
        },"Stable circular orbit from the ISCO to the disc edge");
    setting(x,y+290,w,"Orbital period at infinity",durationLabel(tg*orbit::period(r,shown.spin)));
    const auto now=renderer.curve.at(shown.emitterPhase);
    double peak=renderer.curve.peak;
    setting(x,y+317,w,"Total flux / peak",peak>0.?fmt("%.3f %%",100.*now.total()/peak):"—");
    ui.line(x,y+340,x+w,y+340,.9f,line);
    float t=y+363;
    ui.text("Image",x,t,12,muted,Medium);
    ui.text("Share",x+.469f*w,t,12,muted,Medium,Right);
    ui.text("Mean time",x+.78f*w,t,12,muted,Medium,Right);
    ui.text("Mean g",x+w,t,12,muted,Medium,Right);
    for(int j=0;j<echo::orders;j++){
        const auto& m=now.image[j];
        float k=t+28*(j+1);
        Rect row{x-6,k-14,w+12,28};
        if(hover(row))ui.box(row,7,soft);
        hot(row,"Jump to the brightest phase of this image",[this,j]{jumpToPeak(*this,j);});
        bool signal=m.flux>0;
        double share=signal?100.*m.flux/now.total():0.;
        ui.dot({x+3,k},3,bands[j]);
        ui.text(names[j],x+13,k,13,bands[j],Medium);
        ui.text(signal?(share<.01?Str("<0.01%"):fmt("%.2f%%",share)):"—",x+.469f*w,k,12.5f,white,Mono,Right);
        ui.text(signal?durationLabel(m.delay*tg):"—",x+.78f*w,k,12.5f,white,Mono,Right);
        ui.text(signal?fmt("%.4f",m.g):"—",x+w,k,12.5f,white,Mono,Right);
    }
    ui.line(x,y+469,x+w,y+469,.9f,line);
    if(sim.layer==Layer::Thermal||sim.layer==Layer::Visible){
        switcher({x,y+481,w,34},"Dim background",lab.dimDisc,[this]{lab.dimDisc=!lab.dimDisc;},
            "Display only  ·  The detector measures the emitter alone");
    }else{
        button({x,y+479,w,36},"View emitter",Icon::Sun,[this]{sim.layer=Layer::Thermal;});
    }
    ui.text("Travel times use Kerr–Schild coordinates.",x,y+529,12.5f,secondary);
    double rays=double(active.width)*active.height+renderer.extraRays()-renderer.edges-renderer.subrings;
    ui.text(fmt("Detector   %d × %d   ·   %.2fM rays",active.width,active.height,rays*1.e-6),
        x,y+549,11.5f,muted,Mono);
    button({x,y+571,w,39},"Export light curve",Icon::Export,[this]{exportEcho();},false,
        "Save one cycle with flux, travel time and frequency shift  ·  F9");
}
void writeEchoCSV(const fs::path& file,const Scene& s,const Scan& scan,const Render& detector){
    if(!(s.emitter>0&&s.disk))throw std::runtime_error("The emitter needs a visible disc.");
    if(!file.parent_path().empty())fs::create_directories(file.parent_path());
    std::ofstream f(file);
    f<<"phase_rad,phase_deg,order,flux_sr,total_sr,share,mean_lookback_M,mean_lookback_s,mean_g,"
       "radius_M,sigma_rad,period_s,spin,mass_solar,outer_M,camera_r_M,theta_rad,phi_rad,"
       "pitch_rad,yaw_rad,roll_rad,fov_rad,grid_width,grid_height,aspect,shift_x,shift_y,"
       "edge_pixels,edge_side,subring_pixels,subring_side\n"
     <<std::setprecision(16);
    double tg=orbit::massSeconds(s.mass);
    for(int i=0;i<echo::samples;i++){
        auto& p=detector.curve.data[i];
        for(int j=0;j<echo::orders;j++){
            auto& m=p.image[j];
            f<<2*pi*i/echo::samples<<','<<360.*i/echo::samples<<','<<(j==2?"2+":j?"1":"0")
             <<','<<m.flux<<','<<p.total()<<',';
            if(p.total()>0.)f<<m.flux/p.total();
            if(m.flux>0.)f<<','<<m.delay<<','<<m.delay*tg<<','<<m.g;
            else f<<",,,";
            f<<','<<s.emitter<<','<<echo::sigma<<','<<tg*orbit::period(s.emitter,s.spin)
             <<','<<s.spin<<','<<s.mass<<','<<s.outer<<','<<s.view.r<<','<<s.view.theta<<','<<s.view.phi
             <<','<<s.view.pitch<<','<<s.view.yaw<<','<<s.view.roll<<','<<s.view.fov
             <<','<<scan.width<<','<<scan.height<<','<<scan.aspect<<','<<scan.shiftX<<','<<scan.shiftY
             <<','<<detector.edges<<','<<detector.edgeSide<<','<<detector.subrings<<','<<detector.ringSide<<'\n';
        }
    }
    if(!f.flush())throw std::runtime_error("Could not save the light curve.");
}
void App::exportEcho(){
    if(!shown.disk||!shown.emitter){hint("Enable the disc to measure its light curve");return;}
    try{
        auto t=std::chrono::system_clock::now().time_since_epoch();
        auto file=exports/("Light-"+std::to_string(std::chrono::duration_cast<std::chrono::milliseconds>(t).count())+".csv");
        writeEchoCSV(file,shown,active,renderer);
        hint("Light curve saved to Pictures / Umbra");
    }catch(const std::exception&){hint("Could not save the light curve");}
}
}
