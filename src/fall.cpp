#include "app.hpp"
#include <cmath>
#include <chrono>
#include <iomanip>
#include <locale>

namespace umbra {
using namespace palette;
// A fixed, mode-independent measurement grid includes both the physical
// horizon crossing and the endpoint of the local solution exactly.
void writePlungeCSV(const fs::path& file,double spin,double mass){
    Flight sample(spin);
    double seconds=orbit::massSeconds(mass);
    double tideScale=2/(seconds*seconds*orbit::g0);
    if(!file.parent_path().empty())fs::create_directories(file.parent_path());
    std::ofstream out(file);
    if(!out)throw std::runtime_error("Could not create the plunge CSV.");
    out.imbue(std::locale::classic());
    out<<"replay_fraction,stage,mass_solar,spin,horizon_M,stop_M,"
          "proper_s,t_KS_s,r_M,r_km,theta_rad,phi_KS_rad,dtKS_dtau,dr_dtau,dphiKS_dtau_M,"
          "tide_max_g_2m,tide_mid_g_2m,tide_min_g_2m,"
          "receiver_elapsed_s,observer_tKS_s,emission_proper_s,emission_tKS_s,"
          "emission_r_M,KS_travel_s,frequency_ratio\n"<<std::setprecision(16);
    for(int i=0;i<=1000;i++){
        sample.seek(i/1000.);
        const auto& state=sample.local;
        const auto& eye=sample.distant;
        const char* stage=sample.progress<fallHorizon?"exterior":sample.progress==fallHorizon?"horizon":
                          sample.progress<fallLimit?"interior":sample.progress==fallLimit?"guard":"receiver_only";
        out<<sample.progress<<','<<stage<<','<<mass<<','<<spin<<','
           <<orbit::horizon(spin)<<','<<sample.plunge.stopRadius()<<',';
        if(sample.progress<=fallLimit){
            auto tide=orbit::tidalAxes(state.r,spin,state.theta);
            out<<state.tau*seconds<<','<<state.tKS*seconds<<','<<state.r<<','
               <<state.r*orbit::massKm(mass)<<','<<state.theta<<','<<state.phi<<','
               <<state.ut<<','<<state.ur<<','<<state.uphi<<','<<tide.stretch*tideScale<<','
               <<tide.middle*tideScale<<','<<tide.compression*tideScale<<',';
        }else out<<",,,,,,,,,,,,";
        out<<eye.reception*seconds<<','<<eye.observerKS*seconds<<',';
        if(eye.valid)out<<eye.tauEmit*seconds<<','<<eye.tEmit*seconds<<','<<eye.rEmit<<','
                        <<eye.travel*seconds<<','<<eye.shift;
        else out<<",,,,";
        out<<'\n';
    }
    if(!out.flush())throw std::runtime_error("Could not finish writing the plunge CSV.");
}
void App::exportFall(){
    if(writing.valid()){hint("Finishing the previous export");return;}
    try{
        auto t=std::chrono::system_clock::now().time_since_epoch();
        auto ms=std::chrono::duration_cast<std::chrono::milliseconds>(t).count();
        fs::path name=exports/("Plunge-"+std::to_string(ms)+".csv");
        writing=std::async(std::launch::async,[name,a=sim.spin,m=sim.mass]{writePlungeCSV(name,a,m);});
        hint("Saving both clocks and tidal data…");
    }catch(const std::exception&){hint("Could not start the export");}
}
void App::falling(){
    auto& state=fall.local;auto& eye=fall.distant;
    double tg=orbit::massSeconds(sim.mass);
    double tides=orbit::tidesG(state.r,sim.spin,state.theta,sim.mass);
    const bool limit=fall.progress>=fallLimit;
    const bool crossed=fall.progress>=fallHorizon;
    const bool duo=dualView();
    const Color accent=crossed?warm:aqua;
    ui.gradient({0,H-320,W,163},Color(0x03060b,0),Color(0x03060b,.68));
    ui.gradient({0,H-157,W,157},Color(0x03060b,.68),Color(0x03060b,.97));
    ui.gradient({0,70,340,H-70},Color(0x03060b,.37),Color(0x03060b,0),true);
    float x=33;
    float y=110;
    Rect group{x,y,285,42};
    ui.box(group,21,Color(0x0e1219,.92));ui.outline(group,21,line);
    auto choose=[&](float offset,float w,SV label,double mass){
        Rect p{x+offset,y+4,w,34};
        bool on=std::abs(sim.mass-mass)<1.e-6;
        if(on||hover(p))ui.box(p,17,on?Color(0x38464c):soft);
        ui.text(label,p.mid(),13.4f,on?aqua:white,Medium);
        hot(p,"Switch mass at the same point in the fall",[this,mass]{sim.mass=mass;});
    };
    choose(4,114,"Stellar  ·  10",10);choose(121,160,"Supermassive  ·  4.3M",4.3e6);
    ui.text(massLabel(sim.mass)+"    /    "+modelName(sim.spin),x+6,y+66,13,white,Medium);
    auto beacon=[&](Rect frame){
        if(!eye.valid)return;
        // TelescopeFrame uses the original half-height field normalization.
        // The wide comparison lens changes the projection, never the ray.
        float h=.5f*frame.h/float(telescopeZoom());
        Point source{frame.cx()+float(eye.x)*h,frame.cy()-float(eye.y)*h};
        if(!frame.pad(5).has(source))return;
        float power=clamp(float(eye.shift/.66),0.f,1.f),scale=duo?1.55f:1.f;
        Color color=mixColor(danger,aqua,power);
        ui.ring(source,8*scale,ink.fade(.78),3.4);
        ui.ring(source,8*scale,color.fade(.44+.56*power),1.4);
        ui.dot(source,3.2f*scale,ink);
        ui.dot(source,2.4f*scale,color.fade(std::sqrt(power)));
        bool left=duo&&source.x+225>W;
        float side=left?-1.f:1.f;
        Point q=source+Point{12*side,-14}*scale;
        ui.line(source+Point{6*side,-6}*scale,q,2.9,ink);
        ui.line(source+Point{6*side,-6}*scale,q,1.3f,color);
        ui.line(q,q+Point{16*side,0},2.9,ink);
        ui.line(q,q+Point{16*side,0},1.3f,color);
        if(duo){
            Rect label{q.x+(left?-196:15),q.y-31,181,62};
            ui.box(label,11,Color(0x080d13,.93f));
            ui.dot({label.x+17,label.y+18},2.8f,color);
            ui.text("LAST EMISSION",label.x+29,label.y+18,10.8f,color,Bold,Left,1.35f);
            ui.text(durationLabel(eye.tauEmit*tg,3)+" proper",label.x+14,label.y+41,13.5f,white,Medium);
        }
    };
    if(duo){
        ui.line(W*.5f,86,W*.5f,H-118,1,line);
        shield({W*.5f,84,W*.5f,H-207});
        float tx=W*.5f+32;
        ui.box({tx-13,101,220,76},14,Color(0x060b11,.88));
        ui.icon(Icon::Telescope,{tx+11,129},23,aqua);
        ui.text("Distant observer",tx+34,129,18,white,Medium);
        ui.text("Receiver at 120 M",tx+34,158,13.5f,secondary);
        beacon({W*.5f,0,W*.5f,H});
        tool({W-365,106,43,43},Icon::Export,"Export measurements  ·  F9",[this]{exportFall();});
        tool({W-74,106,43,43},Icon::Contract,"Return to inset  ·  T",[this]{key(SDL_SCANCODE_T,SDL_KMOD_NONE);});
    }else if(pane!=Pane::Settings&&pane!=Pane::Parameters){
        Rect scope{W-359,96,331,423};
        panel(scope);
        float lx=scope.x+17,t=scope.y+26,w=scope.w-34;
        ui.icon(Icon::Telescope,{lx+10,t},19,aqua);
        ui.text("Distant observer",lx+29,t,16.2f,white,Medium);
        ui.text("120 M",lx+w-66,t,12.8,muted,Mono,Right);
        tool({lx+w-61,t-15,30,30},Icon::Export,"Export measurements  ·  F9",[this]{exportFall();},false,false,16);
        Rect frame{scope.x+12,t+24,307,175.43f};
        ui.image(frame,10);
        ui.outline(frame,10,line,.85f);
        auto change=[this]{key(SDL_SCANCODE_T,SDL_KMOD_NONE);};
        tool({lx+w-28,t-15,30,30},Icon::Expand,"Compare clocks side by side  ·  T",change,false,false,16);
        hot(frame,"Compare clocks side by side  ·  T",change);
        beacon(frame);
        ui.text("Receiver clock",lx,t+224,13.4,secondary);
        ui.text(durationLabel(eye.reception*tg),lx+w,t+224,13.4,white,Mono,Right);
        setting(lx,t+252,w,"Last seen at",eye.valid?fmt("%.4f M",eye.rEmit):"Track ended",aqua);
        setting(lx,t+280,w,"Frequency ratio",eye.valid?scientific(eye.shift,4):"—",warm);
        setting(lx,t+308,w,"KS light travel time",eye.valid?durationLabel(eye.travel*tg):"—");
        ui.line(lx,t+330,lx+w,t+330,.95f,line);
        ui.text("The marker follows delayed light. No signal",lx,t+353,12.7f,secondary);
        ui.text("from inside the horizon reaches this view.",lx,t+373,12.7f,secondary);
        Rect info{W-359,535,331,149};
        panel(info);
        section(lx,info.y+24,"Horizon tides across 2 meters");
        double rp=orbit::horizon(sim.spin);
        auto compareTide=[&](double m,float yy,SV label){
            double v=orbit::tidesG(rp,sim.spin,state.theta,m);
            setting(lx,info.y+yy,w,label,scientific(v,3)+" g",v>1?warm:aqua);
        };
        compareTide(10,56,"10 solar masses");
        compareTide(4.3e6,82,"4.3 million solar masses");
        ui.text("Same spin and polar angle. Tides scale as M⁻².",lx,info.y+122,12.2f,muted);
    }
    if(limit){
        Rect notice{clamp(center()-250,332.f,W-874),98,500,87};
        if(duo){
            // Reserve a column for the color scale and GPU readout.
            notice.w=clamp(W*.5f-363,295.f,370.f);
            notice.x=std::max(340.f,W*.25f-notice.w*.5f);
            notice.y=202;
        }
        panel(notice,13);
        ui.text("Local calculation stopped",notice.cx(),notice.y+24,16,white,Medium,Center);
        bool inner=fall.plunge.stopRadius()>orbit::Plunge::radiusFloor+1.e-10;
        ui.text(inner?"Stopped before the unstable inner horizon.":"Radius limit before the singular region.",
            notice.cx(),notice.y+48,13.2,secondary,Regular,Center);
        ui.text("Only the distant receiver clock continues.",notice.cx(),notice.y+67,13.2,secondary,Regular,Center);
    }
    float bottom=H-97;
    Str status=limit?"Local limit":crossed?(fall.progress==fallHorizon?"At the horizon":"Inside the horizon"):"Free fall";
    ui.dot({x+3,bottom-85},3.5f,accent);
    tag(x+16,bottom-85,status,accent);
    ui.text(durationLabel(state.tau*tg,3),x,bottom-44,31,white,Medium);
    ui.text("Proper time",x,bottom-13,13,secondary);
    auto column=[&](float left,SV value,SV label,Color tint){
        ui.text(value,left,bottom-43,20,tint,Medium);
        ui.text(label,left,bottom-13,13,secondary);
    };
    column(x+(duo?213:245),fmt("%.3f M",state.r),"Radius",white);
    column(x+(duo?350:400),scientific(tides,3)+" g","Tidal stretch over 2 m",tides>1?warm:white);
    if(duo){
        float tx=W*.5f+32;
        ui.dot({tx+3,bottom-85},3.5f,aqua);
        tag(tx+16,bottom-85,"Light received",aqua);
        ui.text(durationLabel(eye.reception*tg,3),tx,bottom-44,31,white,Medium);
        ui.text("Receiver clock",tx,bottom-13,13,secondary);
        column(tx+211,eye.valid?fmt("%.4f M",eye.rEmit):"—","Last seen at",aqua);
        column(tx+357,eye.valid?scientific(eye.shift,4):"—","Frequency ratio",warm);
        if(W>1440)column(tx+506,eye.valid?durationLabel(eye.travel*tg):"—","KS light travel time",white);
        if(W>1440)column(x+538,fmt("%.3f",state.ut),"KS time / proper time",white);
    }else column(x+612,fmt("%.3f",state.ut),"KS time / proper time",white);
    auto back=wrapped(fall.look.yaw);
    float by=duo?107.f:bottom-53;
    tool({duo?W-308:W-406,by,41,41},Icon::Layers,"Observation layer  ·  V",[this]{setPane(Pane::Layers);},pane==Pane::Layers||sim.layer!=Layer::Thermal);
    button({duo?W*.5f-185:W-355,by,154,41},std::abs(back)<pi*.5?"Look back":"Look ahead",Icon::Swap,
        [this]{key(SDL_SCANCODE_F,SDL_KMOD_NONE);},false,"Reverse the view  ·  F");
    button({duo?W-250:W-188,by,156,41},"Parameters",Icon::Adjust,[this]{setPane(Pane::Parameters);},pane==Pane::Parameters);
    tool({x,H-72,43,43},fall.progress>=1?Icon::Reset:paused?Icon::Play:Icon::Pause,
        "Play or pause  ·  Space",[this]{togglePause();},true,false,20);
    tool({x+55,H-70,39,39},Icon::Reset,"Restart the plunge  ·  R",[this]{resetView();},false,false,19);
    float xa=x+116,xb=W-167,sw=xb-xa,yc=H-51;
    ui.box({xa,yc-2,sw,4},2,Color(0x434a55));
    ui.box({xa,yc-2,sw*float(fall.progress),4},2,accent);
    grab({xa-5,yc-20,sw+10,40},"Scrub along the trajectory",[this,xa,sw](float mx,float){
        fall.seek((mx-xa)/sw);paused=true;lastMove=total;});
    auto tick=[&](double t0,SV label){
        float l=xa+float(t0)*sw;
        ui.line(l,yc-7,l,yc+7,1.5f,secondary);
        Rect q{l-59,yc-39,118,29};
        ui.text(label,l,yc-23,12,hover(q)?aqua:secondary,Medium,Center);
        hot(q,"Jump to "+Str(label),[this,t0]{fall.seek(t0);paused=true;lastMove=total;});
    };
    tick(fallHorizon,"Event horizon");tick(fallLimit,"Local limit");
    float handle=xa+sw*float(fall.progress);
    ui.dot({handle,yc},8,ink);ui.dot({handle,yc},6.2f,accent);
    ui.text(proper?"Clock matched":"Time-scaled replay",xa,yc+25,12,muted);
    if(proper)ui.text(limit?"1 receiver s / s":"1 proper s / s",xa+139,yc+25,12,secondary,Mono);
    else if(!limit)ui.text(durationLabel(fall.clockRate*tg*speeds[speed])+" proper / s",xa+139,yc+25,12,secondary,Mono);
    ui.text(limit?"Receiving earlier light":"Drag to look around",xb,yc+25,12.5,secondary,Medium,Right);
    Rect p{W-137,yc-19,105,38};
    ui.box(p,19,hover(p)||pane==Pane::Playback?Color(0x27313e):Color(0x1b212b));
    ui.text(clockLabel(),p.cx()-8,p.cy(),14,white,Medium,Center);
    ui.icon(Icon::Down,{p.r()-21,p.cy()},15,white);
    hot(p,"Replay speed",[this]{setPane(Pane::Playback);});
}
}
