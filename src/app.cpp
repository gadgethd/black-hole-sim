#include "app.hpp"
#include <chrono>
#include <ctime>
#include <iostream>
#include <iomanip>
#include <limits>

namespace umbra {
Str units(double x,int digits){
    Str s=fmt("%.*f",digits,x);
    if(s.find('.')!=Str::npos){while(s.back()=='0')s.pop_back();if(s.back()=='.')s.pop_back();}
    return s;
}
Str scientific(double x,int digits){
    if(!std::isfinite(x))return "∞";
    if(std::abs(x)<1.e-24)return "0";
    if(std::abs(x)>=.01&&std::abs(x)<10000)return units(x,digits);
    int e=int(std::floor(std::log10(std::abs(x))));
    return fmt("%.*fe%+d",digits,x/std::pow(10.,e),e);
}
Str massLabel(double m){
    if(m>=1.e9)return units(m/1.e9,3)+"B M⊙";
    if(m>=1.e6)return units(m/1.e6,3)+"M M⊙";
    if(m>=1.e3)return units(m/1.e3,3)+"k M⊙";
    return units(m,2)+" M⊙";
}
Str lengthLabel(double km){
    if(km>=1e9)return units(km/1e9,2)+"B km";
    if(km>=1e6)return units(km/1e6,2)+"M km";
    if(km>=1e4)return units(km/1e3,2)+"k km";
    return units(km,2)+" km";
}
Str durationLabel(double t,int digits){
    if(!std::isfinite(t))return "∞";
    if(t==0)return "0 s";
    if(t<1.e-3)return fmt("%.*f µs",digits,t*1e6);
    if(t<1)return fmt("%.*f ms",digits,t*1000.);
    if(t>=86400)return fmt("%.*f d",digits,t/86400.);
    if(t>=3600)return fmt("%.*f h",digits,t/3600.);
    if(t>=120)return fmt("%.*f min",digits,t/60.);
    return fmt("%.*f s",digits,t);
}
void Flight::seek(double p){
    progress=clamp(p,0.,1.);
    const double crossing=plunge.horizonTau(),end=plunge.duration();
    // A presentation clock dilates the brief final interval for inspection.
    // Values on the instruments always use the physical geodesic clocks.
    const double x=std::min(1.,progress/fallHorizon);
    double tau=crossing*x*(1.88-.88*x);
    clockRate=crossing*(1.88-1.76*x)/(fallHorizon*36.);
    if(progress>=fallHorizon){
        double u=std::min(1.,(progress-fallHorizon)/(fallLimit-fallHorizon));
        tau=crossing+(end-crossing)*u*(1.76-.76*u);
        clockRate=(end-crossing)*(1.76-1.52*u)/((fallLimit-fallHorizon)*36.);
        if(progress>=fallLimit){tau=end;clockRate=0;}
    }
    local=plunge.atTau(tau);
    double extra=std::max(0.,(progress-fallLimit)/(1.-fallLimit));
    elapsed=local.tKS*scope.lapse()+extra*tail();
    distant=scope.atReception(elapsed);
}
double Flight::tail()const{
    double arrival=plunge.atTau(plunge.duration()).tKS*scope.lapse();
    return clamp(scope.duration()-arrival-.001,0.,42.);
}
void Flight::advanceProper(double durationM){
    if(durationM<=0||progress>=1)return;
    // Invert the two display quadratics to keep the timeline markers
    // fixed as the observer clock advances at one physical second per s.
    auto inverse=[](double x,double b){
        return 2*x/(1+b+std::sqrt(sq(1+b)-4*b*x));
    };
    double crossing=plunge.horizonTau(),limit=plunge.duration();
    double extra=std::max(0.,(progress-fallLimit)/(1.-fallLimit))*tail();
    double next=local.tau+extra+durationM;
    if(next<crossing)seek(fallHorizon*inverse(next/crossing,.88));
    else if(next<limit)seek(fallHorizon+(fallLimit-fallHorizon)*inverse((next-crossing)/(limit-crossing),.76));
    else if(tail()>0)seek(fallLimit+(1.-fallLimit)*(next-limit)/tail());
    else seek(1.);
}
View Flight::camera()const{
    View v=look;v.r=local.r;v.theta=local.theta;v.phi=local.phi;
    v.rain=true;v.stereo=true;
    if(autoLens){
        const double b=clamp((r0-v.r)/(r0-orbit::horizon(plunge.spin())),0.,1.);
        const double f=clamp((orbit::horizon(plunge.spin())-v.r)/(orbit::horizon(plunge.spin())-plunge.stopRadius()),0.,1.);
        v.fov=(76.+53.*b*b+52.*f)*rad;
    }
    return v;
}
void Readout::tick(double dt,const RenderStats& s,Quality q,bool motion){
    if(dt<=0||dt>1.)return;
    double a=1.-std::exp(-dt*6.);
    times.push_back(float(dt*1e3));if(times.size()>130)times.pop_front();
    frameMs=frameMs<=0?dt*1e3:mix(frameMs,dt*1e3,a);
    if(s.traced&&s.traceMs>0&&s.traceMs<80)ray=ray==0?s.traceMs:mix(ray,double(s.traceMs),a);
    if(s.shadeMs>0&&s.shadeMs<80)light=light==0?s.shadeMs:mix(light,double(s.shadeMs),a);
    ++frames;elapsed+=dt;
    if(elapsed>=.35){
        fps=frames/elapsed;
        frames=0;elapsed=0;
    }
    // A missed swap can last several refresh intervals with no increase
    // in GPU cost. Count late frames, but don't change the ray grid for
    // an isolated compositor stall. Leave it visible on the frame graph.
    if(q!=Quality::Adaptive||!motion){
        samples=late=over=0;window=cost=0;
        if(q!=Quality::Adaptive)scale=1;
        return;
    }
    ++samples;late+=dt>.0195;window+=std::min(dt,.045);
    if(s.traced&&s.traceMs>0&&s.shadeMs>0){
        const double ms=std::min(80.,double(s.traceMs+s.shadeMs));
        const double w=1.-std::exp(-14.*std::min(.02,dt));
        cost=cost?mix(cost,ms,w):ms;
        over=ms>14.6?over+1:std::max(0,over-2);
    }
    // Respond to sustained expensive trajectories before the next
    // cadence check. Wait for a fresh timing window after each change.
    bool burst=over>=4&&cost>14.1&&samples>=6;
    if(window<.30&&!burst)return;
    if((burst||cost>14.65||late*2>samples)&&scale>.46f){
        float drop=(scale>.99f&&cost<18.&&late*4<3*samples)?.05f:.1f;
        scale=std::max(.45f,scale-drop);
    }else if(cost<11.8&&late*4<samples&&scale<1.f)scale=std::min(1.f,scale+.1f);
    window=0;samples=late=over=0;
}
App::App(SDL_Window* w,bool allowCuda,bool invisible):window(w),renderer(allowCuda),fall(sim.spin),hidden(invisible){
    if(!hidden){hand=SDL_CreateSystemCursor(SDL_SYSTEM_CURSOR_POINTER);crosshair=SDL_CreateSystemCursor(SDL_SYSTEM_CURSOR_CROSSHAIR);}
    auto picture=SDL_GetUserFolder(SDL_FOLDER_PICTURES);
    exports=picture?fs::u8path(picture)/"Umbra":fs::current_path()/"captures";
}
App::~App(){
    if(hand)SDL_DestroyCursor(hand);
    if(crosshair)SDL_DestroyCursor(crosshair);
}
void App::resize(int w,int h){
    width=w;height=h;
    px=std::min(w/1320.f,h/900.f);
    px=std::max(.34f,std::min(4.f,px));
    W=w/px;H=h/px;
}
float App::railWidth()const{return clamp(W*.247f,350.f,400.f);}
float App::reserved()const{
    if(dualView())return W*.5f;
    if(!hud)return 0;
    if(pane==Pane::Help)return mode==Mode::Lab?railWidth()+34:0;
    if(pane==Pane::Parameters||pane==Pane::Settings)return 373;
    if(mode==Mode::Lab)return railWidth()+32;
    if(mode==Mode::Fall)return 353;
    return 0;
}
void App::setMode(Mode m){
    if(mode==m){pane=Pane::None;return;}
    // The atmospheric camera and the two thin-disc instruments use
    // different brightness ranges. Remember each exposure separately.
    cameraExposure[int(mode)]=sim.exposure;
    sim.exposure=cameraExposure[int(m)];
    mode=m;pane=Pane::None;paused=false;autoOrbit=false;manual=false;flyby.active=false;hud=true;grid=false;
    if(mode==Mode::Fall){
        fall=Flight(sim.spin);sim.layer=Layer::Thermal;
    }else if(mode==Mode::Explore)sim.layer=Layer::Thermal;
    if(mode==Mode::Lab){lab=Inspector{};lab.radius=std::max(8.,orbit::isco(sim.spin)+.1);}
    lastMove=total;
}
void App::toggleFlyby(double start){
    if(mode!=Mode::Explore)return;
    if(flyby.active){flyby.active=false;return;}
    manual=autoOrbit=paused=false;
    pane=Pane::None;
    flyby={true,start,sim.view};
    sim.view=flyby.at(start);
    lastMove=total;
}
void App::togglePause(){
    if(mode==Mode::Fall&&fall.progress>=1){fall.seek(0);paused=false;return;}
    paused=!paused;
}
void App::toggleFullscreen(){
    if(hidden)return;
    bool now=(SDL_GetWindowFlags(window)&SDL_WINDOW_FULLSCREEN)!=0;
    if(SDL_SetWindowFullscreen(window,!now))full=!now;else hint(SDL_GetError());
}
void App::resetView(){
    autoOrbit=false;manual=false;flyby.active=false;lastMove=total;
    if(mode==Mode::Fall){
        fall=Flight(sim.spin);paused=true;hint("Back at the release point");
    }else{
        sim.view=mode==Mode::Explore?presetScene(0).view:View{};lab.x=-.31;lab.y=.49;hint("Camera reset");
    }
}
Scene presetScene(int n){
    Scene sim{};
    sim.heightScale=1.;sim.gas=1.5;sim.atmosphere=true;
    if(n==0){
        sim.view.r=66;sim.view.theta=82.25*rad;sim.view.roll=-.66*rad;sim.view.fov=26.1*rad;sim.view.phi=9*rad;
        sim.outer=32.;sim.turbulence=1.6;sim.paletteK=4030;sim.exposure=2.14;
        sim.spin=.27;sim.heightScale=1.07;sim.gas=2.42;
        sim.optics=.31;sim.corona=.004;sim.sky=.059;
    }
    if(n==1){sim.mass=10;sim.spin=0;sim.view.theta=83*rad;sim.view.r=49;sim.view.roll=0;sim.outer=32;}
    if(n==2){
        sim.mass=6.5e9;sim.spin=.94;sim.view.theta=32*rad;sim.view.r=48;sim.view.fov=48*rad;sim.view.roll=0;
        sim.outer=17;sim.exposure=1.06;sim.paletteK=4290;sim.sky=.3;
    }
    if(n==3){
        sim.spin=.998;sim.mass=12;sim.view.r=27;sim.view.theta=77*rad;sim.view.fov=59*rad;sim.view.roll=-12*rad;
        sim.outer=18;sim.exposure=1.7;sim.paletteK=4560;sim.sky=.29;sim.heightScale=.68;sim.gas=.66;
    }
    if(n==4){sim.spin=-.84;sim.view.r=52;sim.view.theta=88*rad;sim.view.roll=7*rad;sim.outer=36;}
    if(n==5){sim.spin=0;sim.disk=false;sim.sky=4;sim.view.r=12;sim.view.fov=71*rad;sim.view.roll=0;}
    if(n==6){
        sim.mass=6.5e9;sim.spin=.86;sim.disk=false;sim.corona=.32;sim.sky=.22;
        sim.view.theta=50*rad;sim.view.roll=-44*rad;sim.view.fov=25*rad;
        sim.paletteK=2600;sim.exposure=-.6;sim.optics=.25;
    }
    if(n==7){
        sim.view.theta=79.4*rad;sim.view.roll=-16.5*rad;sim.view.fov=35.5*rad;sim.view.phi=152*rad;
        sim.outer=32;sim.turbulence=1.33;sim.paletteK=3800;sim.exposure=.51;sim.sky=.37;
        sim.optics=.25;sim.heightScale=1.31;sim.corona=.012;
    }
    if(n==8){
        sim.view.theta=88.29*rad;sim.view.roll=-8.7*rad;sim.view.fov=31.5*rad;sim.view.phi=22*rad;
        sim.spin=.4;sim.corona=.022;sim.paletteK=3920;sim.optics=.34;sim.heightScale=1.1;
        sim.turbulence=1.42;sim.exposure=.37;sim.outer=31;sim.sky=.27;sim.gas=.9;
    }
    return sim;
}
void App::preset(int n){
    cameraExposure[int(mode)]=sim.exposure;
    sim=presetScene(n);pane=Pane::None;autoOrbit=false;manual=false;flyby.active=false;paused=false;
    cameraExposure[int(Mode::Explore)]=sim.exposure;
    sim.exposure=cameraExposure[int(mode)];
    if(mode==Mode::Fall)fall=Flight(sim.spin);
    lastMove=total;
}
void App::hint(Str s){toast=std::move(s);toastEnd=total+2.6;}
Str App::clockLabel()const{
    if(mode==Mode::Fall)return proper?"1 s/s":units(speeds[speed])+"×";
    return units(rates[rate])+" M/s";
}
View App::fallCamera()const{
    auto v=fall.camera();
    if(dualView()&&fall.autoLens){
        // The observer keeps a stereographic lens on a narrower sensor.
        // Widen its vertical angle to preserve the view of the limb.
        double widthFactor=std::max(1.,2.24*height/width);
        v.fov=std::min(245*rad,4*std::atan(widthFactor*std::tan(.25*v.fov)));
    }
    return v;
}
void App::move(V v,double dt){
    flyby.active=false;
    auto& c=sim.view;
    double step=dt*.64;
    const double minR=orbit::horizon(sim.spin)+.035;
    if(!manual){
        c.r=minR+(c.r-minR)*std::exp(-v.x*step*1.45);
        c.phi+=step*v.z;c.theta-=step*v.y;
    }else{
        auto axes=c.axes();
        V dv=(axes.forward*v.x+axes.right*v.z+axes.up*v.y)*step;
        // Fly in the Euclidean oblate chart with a fixed aim in the
        // surrounding sky. Each exposure still uses a local ZAMO tetrad.
        auto basis=[](double th,double ph){
            double st=std::sin(th),ct=std::cos(th),sp=std::sin(ph),cp=std::cos(ph);
            return std::array<V,3>{{{st*cp,st*sp,ct},{ct*cp,ct*sp,-st},{-sp,cp,0}}};
        };
        double az=c.phi+std::atan2(sim.spin,c.r);
        auto base=basis(c.theta,az);
        auto global=[&](V z){return base[0]*z.x+base[1]*z.y+base[2]*z.z;};
        V forward=global(axes.forward),right=global(axes.right);
        V position=base[0]*c.r;
        double f=std::hypot(c.r,sim.spin)/c.r;
        position.x*=f;position.y*=f;
        position=position+global(dv)*std::max(.08,c.r-minR);
        double y=dot(position,position)-sim.spin*sim.spin;
        c.r=clamp(std::sqrt(.5*(y+std::hypot(y,2*sim.spin*position.z))),minR,250.);
        double rho=std::hypot(position.x,position.y);
        c.theta=clamp(std::atan2(rho*c.r,position.z*std::hypot(c.r,sim.spin)),.002,pi-.002);
        az=std::atan2(position.y,position.x);c.phi=az-std::atan2(sim.spin,c.r);
        base=basis(c.theta,az);
        c.pitch=std::asin(clamp(-dot(forward,base[1]),-1.,1.));
        c.yaw=std::atan2(dot(forward,base[2]),-dot(forward,base[0]));
        c.roll=0;auto flat=c.axes();
        c.roll=std::atan2(dot(global(flat.up),right),dot(global(flat.right),right));
    }
    c.r=clamp(c.r,minR,250.);c.theta=clamp(c.theta,.002,pi-.002);
    lastMove=total;
}
void App::turn(float dx,float dy){
    flyby.active=false;
    if(drag==Drag::Scrub||(mode==Mode::Fall&&drag!=Drag::Look))return;
    if(drag==Drag::Look){
        auto& v=mode==Mode::Fall?fall.look:sim.view;
        double factor=(mode==Mode::Fall?fallCamera().fov:v.fov)*1.4/H;
        v.yaw=wrapped(v.yaw-dx*factor);v.pitch=clamp(v.pitch+dy*factor,-pi*.499,pi*.499);
        if(mode!=Mode::Fall)manual=true;
    }else{
        auto& v=sim.view;
        v.phi=wrapped(v.phi-dx*3.1/H);
        v.theta=clamp(v.theta-dy*2.15/H,.002,pi-.002);
        autoOrbit=false;
    }
    lastMove=total;
}
void App::probe(Point p){
    auto q=screenCoords(p,H,center());lab.x=q.x;lab.y=q.y;
}
void App::key(SDL_Scancode k,SDL_Keymod mods){
    switch(k){
    case SDL_SCANCODE_ESCAPE:
        if(pane!=Pane::None)pane=Pane::None;
        else if(!hud)hud=true;
        else if(full)toggleFullscreen();
        else running=false;
        break;
    case SDL_SCANCODE_1:setMode(Mode::Explore);break;
    case SDL_SCANCODE_2:setMode(Mode::Fall);break;
    case SDL_SCANCODE_3:setMode(Mode::Lab);break;
    case SDL_SCANCODE_TAB:setMode(Mode((int(mode)+1)%3));break;
    case SDL_SCANCODE_SPACE:togglePause();break;
    case SDL_SCANCODE_F9:
        if(mode==Mode::Fall)exportFall();
        else if(mode==Mode::Lab&&lab.tab==Instrument::Ray)exportRay();
        else if(mode==Mode::Lab&&lab.tab==Instrument::Echoes)exportEcho();
        else hint("Choose Fall, Photons or Echoes to export measurements");
        break;
    case SDL_SCANCODE_F11:toggleFullscreen();break;
    case SDL_SCANCODE_F12:save=true;saveUi=(mods&SDL_KMOD_SHIFT)!=0;break;
    case SDL_SCANCODE_F3:perf=!perf;break;
    case SDL_SCANCODE_F1:case SDL_SCANCODE_SLASH:hud=true;setPane(Pane::Help);break;
    case SDL_SCANCODE_H:hud=!hud;pane=Pane::None;break;
    case SDL_SCANCODE_R:resetView();break;
    case SDL_SCANCODE_F:
        if(mode!=Mode::Fall){
            flyby.active=false;manual=!manual;
            if(!manual)sim.view.yaw=sim.view.pitch=0;
            hint(manual?"Free flight  ·  WASD to move":"Orbit camera  ·  Drag to orbit");
        }else{fall.look.yaw=wrapped(fall.look.yaw+pi);fall.look.pitch=0;}
        break;
    case SDL_SCANCODE_M:
        if(mode==Mode::Explore){
            sim.atmosphere=!sim.inAtmosphereMode();
            sim.disk=true;sim.layer=Layer::Thermal;
            if(sim.atmosphere&&sim.heightScale==0)sim.heightScale=1.;
            hint(sim.atmosphere?"Turbulent atmosphere  ·  emission and absorption":"Opaque disc surface");
            lastMove=total;
        }
        break;
    case SDL_SCANCODE_B:sim.disk=!sim.disk;lastMove=total;break;
    case SDL_SCANCODE_J:toggleFlyby();break;
    case SDL_SCANCODE_O:if(mode!=Mode::Fall){flyby.active=false;autoOrbit=!autoOrbit;}break;
    case SDL_SCANCODE_G:grid=!grid;break;
    case SDL_SCANCODE_L:
        if(mode==Mode::Fall){
            proper=!proper;
            hint(proper?"Matching the observer’s proper clock":"Time-scaled replay");
        }
        break;
    case SDL_SCANCODE_T:
        if(mode==Mode::Fall){hud=true;compare=!compare;pane=Pane::None;slide=reserved();lastMove=total;}
        break;
    case SDL_SCANCODE_C:
        if(mode!=Mode::Fall){critical=!critical;hud=true;}
        else hint("The vacuum critical curve is available in Explore and Science Lab");
        break;
    case SDL_SCANCODE_P:hud=true;setPane(Pane::Parameters);break;
    case SDL_SCANCODE_V:sim.layer=Layer((int(sim.layer)+1)%int(std::size(layersText)));hint(layersText[int(sim.layer)]);break;
    case SDL_SCANCODE_MINUS:case SDL_SCANCODE_EQUALS:{
        int d=k==SDL_SCANCODE_MINUS?-1:1;
        if(mode==Mode::Fall){speed=clamp(speed+d,0,5);proper=false;}
        else rate=clamp(rate+d,0,9);
        hint(clockLabel());break;}
    case SDL_SCANCODE_LEFT:case SDL_SCANCODE_RIGHT:
        if(mode==Mode::Fall){fall.seek(fall.progress+(k==SDL_SCANCODE_LEFT?-.01:.01));paused=true;}
        break;
    case SDL_SCANCODE_RETURN:if(mods&SDL_KMOD_ALT)toggleFullscreen();break;
    default:break;
    }
}
void App::handle(const SDL_Event& e){
    auto pointer=[&](float x,float y){
        int w=width,h=height;
        if(!hidden)SDL_GetWindowSize(window,&w,&h);
        return Point{x*W/std::max(1,w),y*H/std::max(1,h)};
    };
    auto over=[&]()->Hot*{
        if(!hud)return nullptr;
        for(auto it=areas.rbegin();it!=areas.rend();++it)if(it->box.has(mouse))return &*it;
        return nullptr;
    };
    switch(e.type){
    case SDL_EVENT_QUIT:case SDL_EVENT_WINDOW_CLOSE_REQUESTED:running=false;break;
    case SDL_EVENT_WINDOW_FOCUS_LOST:drag=Drag::None;scrub={};break;
    case SDL_EVENT_WINDOW_ENTER_FULLSCREEN:full=true;break;
    case SDL_EVENT_WINDOW_LEAVE_FULLSCREEN:full=false;break;
    case SDL_EVENT_KEY_DOWN:
        if(!e.key.repeat||e.key.scancode==SDL_SCANCODE_LEFT||e.key.scancode==SDL_SCANCODE_RIGHT)
            key(e.key.scancode,e.key.mod);
        break;
    case SDL_EVENT_MOUSE_BUTTON_DOWN:{
        mouse=pointer(e.button.x,e.button.y);initial=prev=mouse;mouseButton=e.button.button;
        if(auto* hit=over()){
            if(hit->action && mouseButton==SDL_BUTTON_LEFT){
                if(hit->drag){scrub=hit->action;drag=Drag::Scrub;}
                hit->action(mouse.x,mouse.y);
            }
            break;
        }
        if(pane!=Pane::None){pane=Pane::None;break;}
        if(mode==Mode::Lab&&lab.tab==Instrument::Ray&&hud&&mouseButton==SDL_BUTTON_LEFT){
            drag=Drag::Probe;probe(mouse);
        }else if(mode==Mode::Fall||mouseButton==SDL_BUTTON_RIGHT||manual)drag=Drag::Look;
        else drag=Drag::Orbit;
        break;}
    case SDL_EVENT_MOUSE_MOTION:{
        mouse=pointer(e.motion.x,e.motion.y);auto d=mouse-prev;hoveredAt=total;prev=mouse;
        if(drag==Drag::Scrub&&scrub)scrub(mouse.x,mouse.y);
        else if(drag==Drag::Probe)probe(mouse);
        else if(drag==Drag::Look||drag==Drag::Orbit)turn(d.x,d.y);
        break;}
    case SDL_EVENT_MOUSE_BUTTON_UP:
        if(e.button.button==mouseButton){drag=Drag::None;scrub={};}
        break;
    case SDL_EVENT_MOUSE_WHEEL:{
        flyby.active=false;
        if(pane==Pane::Help)break;
        double dir=e.wheel.direction==SDL_MOUSEWHEEL_FLIPPED?-1:1;
        double factor=std::exp(-.095*dir*e.wheel.y);
        if(mode==Mode::Fall){
            fall.look.fov=clamp(fallCamera().fov*factor,34*rad,245*rad);fall.autoLens=false;
        }else if(manual||(SDL_GetModState()&SDL_KMOD_CTRL))
            sim.view.fov=clamp(sim.view.fov*factor,6*rad,125*rad);
        else{
            auto& r=sim.view.r;double near=orbit::horizon(sim.spin)+.035;
            r=clamp(near+(r-near)*factor,near+.0001,250.);
        }
        lastMove=total;break;}
    default:break;
    }
}
void App::update(double dt,bool instant){
    if(writing.valid()&&writing.wait_for(std::chrono::seconds(0))==std::future_status::ready){
        try{writing.get();hint("Saved to Pictures / Umbra");}
        catch(const std::exception&){hint("Could not save the export");}
    }
    double raw=dt;dt=std::min(.1,dt);total+=dt;delta=dt;
    bool runningFall=mode==Mode::Fall&&!paused&&fall.progress<fallLimit;
    read.tick(raw,renderer.stats,quality,runningFall||total-lastMove<.2);
    if(!hidden&&SDL_GetWindowFlags(window)&SDL_WINDOW_INPUT_FOCUS){
        auto keys=SDL_GetKeyboardState(nullptr);
        auto axis=[&](SDL_Scancode a,SDL_Scancode b)->double{return int(keys[a])-int(keys[b]);};
        double step=dt*(keys[SDL_SCANCODE_LSHIFT]?3.:1.);
        if(mode!=Mode::Fall){
            V input={axis(SDL_SCANCODE_W,SDL_SCANCODE_S),axis(SDL_SCANCODE_E,SDL_SCANCODE_Q),axis(SDL_SCANCODE_D,SDL_SCANCODE_A)};
            if(input.length()>0)move(input.unit(),step);
            double az=axis(SDL_SCANCODE_RIGHT,SDL_SCANCODE_LEFT);
            double el=axis(SDL_SCANCODE_DOWN,SDL_SCANCODE_UP);
            if(az||el){flyby.active=false;sim.view.phi+=az*step;sim.view.theta=clamp(sim.view.theta+el*step,.002,pi-.002);lastMove=total;}
        }
        auto& v=mode==Mode::Fall?fall.look:sim.view;
        const double roll=axis(SDL_SCANCODE_X,SDL_SCANCODE_Z);
        if(roll){flyby.active=false;v.roll=wrapped(v.roll+roll*step*.6);lastMove=total;}
    }
    sim.view.r=clamp(sim.view.r,orbit::horizon(sim.spin)+.035,250.);
    if(mode==Mode::Fall){
        if(sim.spin!=fall.plunge.spin()){fall=Flight(sim.spin);paused=true;}
        if(!paused){
            if(proper)fall.advanceProper(raw/orbit::massSeconds(sim.mass));
            else fall.seek(fall.progress+dt*speeds[speed]/36.);
            if(fall.progress>=1)paused=true;
        }
    }else{
        if(!paused){
            sim.time+=dt*rates[rate];
            if(flyby.active){
                flyby.elapsed+=dt;
                sim.view=flyby.at(flyby.elapsed);
                lastMove=total;
            }else if(follow)sim.view.phi+=dt*rates[rate]*orbit::frameDrag(sim.view.r,sim.spin,sim.view.theta);
        }
        if(autoOrbit)sim.view.phi+=dt*.095;
        sim.view.phi=wrapped(sim.view.phi);
    }
    shown=sim;
    // The independent paths and transfer functions in the lab are
    // defined on the equatorial plane. Preserve its exact thin limit.
    if(mode!=Mode::Explore)shown.heightScale=shown.corona=shown.gas=0;
    if(!paused&&mode==Mode::Explore&&!captureReady){
        // A fixed fractional exposure at the presentation target avoids
        // sharpness fluctuating with scheduling jitter. It is an angular
        // footprint on the gas, never a blend against the last frame.
        shown.shutter=sim.shutter>0?sim.shutter:rates[rate]/150.;
        shown.drift=follow&&!flyby.active?orbit::frameDrag(sim.view.r,sim.spin,sim.view.theta):0.;
        if(autoOrbit)shown.drift+=.095/rates[rate];
    }
    if(mode==Mode::Lab&&lab.tab==Instrument::Echoes&&sim.disk){
        double r=lab.emitter=clamp(lab.emitter,orbit::isco(sim.spin),sim.outer);
        shown.emitter=r;
        shown.emitterPhase=wrapped(echo::phase0+orbit::omega(r,sim.spin)*sim.time-sim.view.phi);
        shown.background=lab.dimDisc?.015:1.;
    }
    if(mode==Mode::Fall){
        shown.view=fallCamera();shown.time=fall.local.tKS;
        double r=fall.local.r;
        if(sim.layer==Layer::Thermal)
            shown.exposure-=std::log2(1.+10./(r*r))+1.24*r/(r+.6);
    }
    double target=reserved();
    slide=instant||dualView()?target:mix(slide,target,1.-std::exp(-dt*17.));
    if(std::abs(slide-target)<.08)slide=target;
    if(total-lastSensor>.45){lastSensor=total;renderer.sensors();}
    bool photo=captureReady||save;
    bool motion=mobileCapture||(!photo&&(runningFall||total-lastMove<.24||slide!=target));
    float renderScale=quality==Quality::Adaptive&&motion?read.scale:1;
    Quality q=quality==Quality::Adaptive&&!motion?Quality::Settled:quality;
    // With a split sensor, ray trace the local half only. Its optical
    // centre is already correct, even when the instruments are hidden.
    bool refineAtRest=renderer.cuda&&q==Quality::Settled&&mode==Mode::Explore&&(shown.hasDisc()||shown.corona>0.)&&
        (shown.layer==Layer::Thermal||shown.layer==Layer::Visible);
    active=renderer.prepare(shown,localWidth(),height,renderScale,refineAtRest?Quality::Adaptive:q,
        dualView()?0.f:float(slide)/H,0);
    active.improve=refineAtRest;
    active.complete=active.complete||(photo&&!mobileCapture);
    active.hold=paused&&!motion&&mode==Mode::Explore&&shown.hasGas();
}
void App::draw(){
    if(!hidden&&hud!=SDL_CursorVisible()){
        if(hud)SDL_ShowCursor();else SDL_HideCursor();
    }
    if(mode==Mode::Fall&&(hud||dualView())){
        auto& obs=fall.distant;
        Scene external=shown;external.exposure=sim.exposure;external.layer=sim.layer==Layer::Visible?Layer::Visible:Layer::Thermal;
        const double field=2*std::atan(telescopeZoom()*std::tan(.5*obs.fov));
        external.view={obs.r,obs.theta,obs.phi,0,0,0,field,false,false};
        external.time=obs.observerKS;
        int iw=std::max(384,int(std::round(307*px))),ih=int(std::round(iw/1.75));
        if(dualView()){iw=width-width/2;ih=height;}
        auto scope=renderer.prepare(external,iw,ih,1,
            dualView()&&quality==Quality::Precision?Quality::Precision:Quality::Native);
        if(dualView()&&quality==Quality::Adaptive&&read.scale>.99f)scope.refine=1;
        renderer.render(external,scope,iw,ih,true);
    }
    auto& frame=renderer.render(shown,active,localWidth(),height,false,width);
    if(dualView()){
        // Compose both photographed skies before drawing the instruments
        // so a clean capture retains both synchronized viewpoints.
        auto& other=renderer.remote.display;
        glBindFramebuffer(GL_READ_FRAMEBUFFER,other.fb);
        glBindFramebuffer(GL_DRAW_FRAMEBUFFER,frame.fb);
        glBlitFramebuffer(0,0,other.w,other.h,width/2,0,width,height,GL_COLOR_BUFFER_BIT,GL_NEAREST);
        frame.bind();
    }
    if(save&&!saveUi)saveFrame(false);
    ui.begin(width,height,px);areas.clear();
    if(hud){compose();frame.bind();ui.draw(renderer.remote.display.id);}
    if(save&&saveUi)saveFrame(true);
    save=false;ensureGL("Interface");
}
void App::saveFrame(bool withHud){
    try{
        if(writing.valid()){hint("Still saving the previous frame");return;}
        auto now=std::chrono::system_clock::now();
        auto ms=std::chrono::duration_cast<std::chrono::milliseconds>(now.time_since_epoch()).count();
        auto name="Umbra-"+std::to_string(ms)+(withHud?"-instruments.png":".png");
        writing=std::async(std::launch::async,
            [path=exports/name,frame=Snapshot(renderer.primary.display)]{frame.write(path);});
        hint("Saving frame…");
    }catch(const std::exception& e){hint(e.what());}
}
}
