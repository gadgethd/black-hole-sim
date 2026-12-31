#include "app.hpp"
#include <cmath>

namespace umbra {
using namespace palette;
void App::falling(){
    auto& state=fall.local;auto& eye=fall.distant;
    double tg=orbit::massSeconds(sim.mass);
    double tides=orbit::tidesG(state.r,sim.spin,state.theta,sim.mass);
    const bool limit=fall.progress>=fallLimit;
    const bool crossed=fall.progress>=fallHorizon;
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
    if(pane!=Pane::Settings&&pane!=Pane::Parameters){
        Rect scope{W-359,96,331,423};
        panel(scope);
        float lx=scope.x+17,t=scope.y+26,w=scope.w-34;
        ui.icon(Icon::Telescope,{lx+10,t},19,aqua);
        ui.text("Distant observer",lx+29,t,16.2f,white,Medium);
        ui.text("120 M",lx+w,t,12.8,muted,Mono,Right);
        Rect frame{scope.x+12,t+24,307,175.43f};
        ui.image(frame,10);
        ui.outline(frame,10,line,.85f);
        if(eye.valid){
            Point source{frame.cx()+float(eye.x)*frame.h*.5f,frame.cy()-float(eye.y)*frame.h*.5f};
            float power=clamp(float(eye.shift/.66),0.f,1.f);
            Color color=mixColor(danger,aqua,power);
            if(frame.pad(5).has(source)){
                // Instrument reticle. Size is symbolic, the position and
                // frequency are fixed by the null boundary value problem.
                ui.ring(source,8,ink.fade(.78),3.4);
                ui.ring(source,8,color.fade(.44+.56*power),1.2);
                ui.dot(source,3,ink);
                ui.dot(source,2.5f,color.fade(std::sqrt(power)));
                Point q=source+Point{12,-14};
                ui.line(source+Point{6,-6},q,1.3f,color);
                ui.line(q,q+Point{16,0},1.3f,color);
            }
        }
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
        auto compare=[&](double m,float yy,SV label){
            double v=orbit::tidesG(rp,sim.spin,state.theta,m);
            setting(lx,info.y+yy,w,label,scientific(v,3)+" g",v>1?warm:aqua);
        };
        compare(10,56,"10 solar masses");
        compare(4.3e6,82,"4.3 million solar masses");
        ui.text("Same spin and polar angle. Tides scale as M⁻².",lx,info.y+122,12.2f,muted);
    }
    if(limit){
        Rect notice{clamp(center()-250,332.f,W-874),98,500,87};
        panel(notice,13);
        ui.text("Local calculation stopped",notice.cx(),notice.y+24,16,white,Medium,Center);
        bool inner=fall.plunge.stopRadius()>orbit::Plunge::radiusFloor+1.e-10;
        ui.text(inner?"Numerical guard before the unstable inner horizon.":"Numerical radius limit before the singular region.",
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
    column(x+245,fmt("%.3f M",state.r),"Radius",white);
    column(x+400,scientific(tides,3)+" g","Tidal stretch over 2 m",tides>1?warm:white);
    column(x+612,fmt("%.3f",state.ut),"KS time / proper time",white);
    auto back=wrapped(fall.look.yaw);
    tool({W-406,bottom-53,41,41},Icon::Layers,"Observation layer  ·  V",[this]{setPane(Pane::Layers);},pane==Pane::Layers||sim.layer!=Layer::Thermal);
    button({W-355,bottom-53,154,41},std::abs(back)<pi*.5?"Look back":"Look ahead",Icon::Swap,
        [this]{key(SDL_SCANCODE_F,SDL_KMOD_NONE);},false,"Reverse the view  ·  F");
    button({W-188,bottom-53,156,41},"Parameters",Icon::Adjust,[this]{setPane(Pane::Parameters);},pane==Pane::Parameters);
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
    ui.text("Time-scaled replay",xa,yc+25,12,muted);
    if(!limit)ui.text(durationLabel(fall.clockRate*tg*speeds[speed])+" proper / s",xa+139,yc+25,12,secondary,Mono);
    ui.text(limit?"Receiving earlier light":"Drag to look around",xb,yc+25,12.5,secondary,Medium,Right);
    Rect p{W-137,yc-19,105,38};
    ui.box(p,19,hover(p)||pane==Pane::Playback?Color(0x27313e):Color(0x1b212b));
    ui.text(clockLabel(),p.cx()-8,p.cy(),14,white,Medium,Center);
    ui.icon(Icon::Down,{p.r()-21,p.cy()},15,white);
    hot(p,"Replay speed",[this]{setPane(Pane::Playback);});
}
}
