#include "app.hpp"
#include <algorithm>
#include <utility>
#include <cmath>
#include <cctype>

namespace umbra {
using namespace palette;
void App::hot(Rect b,Str tip,std::function<void()> click){
    areas.push_back({b,std::move(tip),[fn=std::move(click)](float,float){fn();},false});
}
void App::grab(Rect b,Str tip,std::function<void(float,float)> action){
    areas.push_back({b,std::move(tip),std::move(action),true});
}
void App::shield(Rect b){areas.push_back({b,{},{},false});}
void App::panel(Rect b,float radius){
    ui.box(b.shift(0,6).pad(-7),radius+7,Color(0,.13));
    ui.box(b.shift(0,3).pad(-3),radius+3,Color(0,.14));
    ui.box(b,radius,Color(0x0d1117,.967));
    ui.outline(b,radius,line,1);
    shield(b);
}
void App::tool(Rect b,Icon item,Str tip,std::function<void()> fn,bool on,bool bg,float size){
    bool h=hover(b);
    if(bg||h||on)ui.box(b,b.h*.5f,on?Color(0xe6f5fa,.97):h?Color(0x3b434e,.91):Color(0x0d121a,.77));
    if(bg&&!on)ui.outline(b,b.h*.5f,line,.86f);
    ui.icon(item,b.mid(),size,on?ink:h?white:Color(0xe6eaf0));
    hot(b,std::move(tip),std::move(fn));
}
void App::button(Rect b,SV label,Icon item,std::function<void()> fn,bool on,Str tip){
    bool h=hover(b);
    ui.box(b,12,on?Color(0xebf6fb):h?Color(0x343d48,.96f):Color(0x151b23,.90f));
    ui.outline(b,12,on?white.fade(.35):line,.9f);
    float size=14,w=ui.width(label,size,Medium);
    Color c=on?ink:white;
    ui.icon(item,{b.cx()-w*.5f-9,b.cy()},18,c,1.85f);
    ui.text(label,b.cx()-w*.5f+9,b.cy(),size,c,Medium);
    hot(b,std::move(tip),std::move(fn));
}
void App::switcher(Rect b,SV label,bool state,std::function<void()> fn,Str tip){
    ui.text(label,b.x,b.cy(),14,hover(b)?white:Color(0xe0e6ef),Medium);
    Rect toggle{b.r()-34,b.cy()-9,34,18};
    ui.box(toggle,9,state?aqua:Color(0x3e4855));
    ui.dot({toggle.cx()+(state?8.f:-8.f),toggle.cy()},6.5f,state?ink:white);
    hot(b,std::move(tip),std::move(fn));
}
void App::slider(Rect b,SV label,SV value,double p,std::function<void(double)> fn,Str tip,bool signedTrack){
    p=clamp(p,0.,1.);
    bool h=hover(b);
    float x=b.x+2,y=b.b()-10,w=b.w-4,xv=x+float(p)*w;
    ui.text(label,b.x,b.y+10,13.5f,Color(0xe1e7ed),Medium);
    ui.text(value,b.r(),b.y+10,13,h?aqua:white,Mono,Right);
    ui.box({x,y-1.65f,w,3.3f},2,Color(0x343d48));
    float zero=x+(signedTrack?w*.5f:0);
    if(signedTrack)ui.line(zero,y-4,zero,y+4,1,dim);
    ui.box({std::min(zero,xv),y-1.65f,std::abs(zero-xv),3.3f},2,aqua.fade(.87));
    if(h)ui.dot({xv,y},10,aqua.fade(.16));
    ui.dot({xv,y},5.25f,white);
    grab(b,std::move(tip),[fn=std::move(fn),x,w](float mx,float){fn(clamp(double((mx-x)/w),0.,1.));});
}
void App::setting(float x,float y,float w,SV label,SV value,Color c){
    ui.text(label,x,y,13.5f,secondary);
    ui.text(value,x+w,y,13.5f,c,Mono,Right);
}
void App::tag(float x,float y,SV label,Color c){
    Str s(label);
    for(auto& k:s)k=char(std::toupper(static_cast<unsigned char>(k)));
    ui.text(s,x,y,11,c,Bold,Left,1.75);
}
void App::section(float x,float y,SV label){
    tag(x,y,label,muted);
}
void App::header(){
    ui.gradient({0,0,W,136},Color(0x020509,.81),Color(0x020509,0));
    ui.logo({50,48},43,white);
    ui.text("UMBRA",85,48,18.6f,white,Bold,Left,4.6);
    hot({24,23,169,48},"Reset the camera  ·  R",[this]{resetView();});
    float w=368,x=(W-w)*.5f;
    Rect group{x,23,w,49};
    ui.box(group,25,Color(0x0c1017,.88));ui.outline(group,25,line,.95);
    shield(group);
    auto modeButton=[&](Rect b,Icon icon,Mode m,SV name,SV key){
        bool on=mode==m,h=hover(b);
        if(h||on)ui.box(b,b.h*.5f,on?Color(0xf0f5f7):soft);
        Color c=on?ink:h?white:secondary;
        float extent=ui.width(name,14,Medium);
        ui.icon(icon,{b.cx()-extent*.5f-9,b.cy()},18.6f,c,on?1.95f:1.8f);
        ui.text(name,b.cx()+12.5f,b.cy(),14,c,Medium,Center);
        hot(b,Str(name)+"  ·  "+Str(key),[this,m]{setMode(m);});
    };
    modeButton({x+5,28,119,39},Icon::Orbit,Mode::Explore,"Explore","1");
    modeButton({x+126,28,93,39},Icon::Fall,Mode::Fall,"Fall","2");
    modeButton({x+221,28,142,39},Icon::Lab,Mode::Lab,"Science Lab","3");
    float r=W-27;
    tool({r-42,27,42,42},full?Icon::Contract:Icon::Expand,"Fullscreen  ·  F11",[this]{toggleFullscreen();});
    tool({r-94,27,42,42},Icon::Help,"Controls and science notes  ·  ? ",[this]{setPane(Pane::Help);},pane==Pane::Help);
    tool({r-146,27,42,42},Icon::Settings,"Display and performance",[this]{setPane(Pane::Settings);},pane==Pane::Settings);
    tool({r-198,27,42,42},Icon::Camera,"Save a clean frame  ·  F12",[this]{save=true;saveUi=false;});
}
void App::transport(float x,float y){
    float width=mode==Mode::Explore?403.f:292.f;
    Rect b{x-width/2,y-26,width,52};
    ui.box(b,26,Color(0x0f141b,.90));ui.outline(b,26,line,.95);shield(b);
    tool({b.x+7,y-19,38,38},paused?Icon::Play:Icon::Pause,paused?"Play  ·  Space":"Pause  ·  Space",
        [this]{togglePause();},true,false,18);
    Rect speedButton{b.x+52,y-18,93,36};
    if(hover(speedButton)||pane==Pane::Playback)ui.box(speedButton,18,soft);
    ui.text(clockLabel(),speedButton.cx()-7,y,13.7f,white,Medium,Center);
    ui.icon(Icon::Down,{speedButton.r()-14,y},13,secondary,2);
    hot(speedButton,"Simulation rate  ·  − / +",[this]{setPane(Pane::Playback);});
    ui.line(b.x+151,y-10,b.x+151,y+10,1,line);
    Rect orb{b.x+159,y-18,124,36};
    if(hover(orb)||autoOrbit)ui.box(orb,18,autoOrbit?aqua.fade(.13):soft);
    ui.icon(Icon::Orbit,{orb.x+17,y},18,autoOrbit?aqua:secondary);
    ui.text("Auto orbit",orb.x+33,y,13.5f,autoOrbit?aqua:white,Medium);
    ui.dot({orb.r()-13,y},2.7f,autoOrbit?aqua:dim);
    hot(orb,"Orbit around the spin axis  ·  O",[this]{key(SDL_SCANCODE_O,SDL_KMOD_NONE);});
    if(mode==Mode::Explore){
        ui.line(b.x+288,y-10,b.x+288,y+10,1,line);
        Rect rail{b.x+293,y-18,102,36};
        bool on=flyby.active;
        if(hover(rail)||on)ui.box(rail,18,on?aqua.fade(.13):soft);
        ui.icon(Icon::Compass,{rail.x+18,y},18,on?aqua:secondary);
        ui.text("Flyby",rail.x+34,y,13.5f,on?aqua:white,Medium);
        ui.dot({rail.r()-13,y},2.7f,on?aqua:dim);
        hot(rail,"Fly over the disc and around the spin axis  ·  J",[this]{toggleFlyby();});
    }
}
void App::explore(){
    ui.gradient({0,H-198,W,198},Color(0x04070c,0),Color(0x04070c,.94));
    float y=H-61;
    float left=34;
    ui.dot({left+3,y-36},3,aqua);
    tag(left+15,y-36,massClass(sim.mass),Color(0xb9d8df));
    Str name=modelName(sim.spin)+" black hole";
    float tw=ui.width(name,26,Medium);
    Rect title{left-6,y-24,tw+43,45};
    ui.text(name,left,y-5,26,white,Medium,Left,-.3f);
    ui.icon(pane==Pane::Presets?Icon::Up:Icon::Down,{left+tw+16,y-3},19,hover(title)?aqua:secondary,2.1f);
    hot(title,"Choose a system",[this]{setPane(Pane::Presets);});
    float x=left;
    auto fact=[&](SV label,SV value,bool sep){
        ui.text(label,x,y+26,13,muted,Regular);
        x+=ui.width(label,13)+7;ui.text(value,x,y+26,13,white,Medium);
        x+=ui.width(value,13,Medium)+14;
        if(sep){ui.line(x,y+20,x,y+32,1.2f,dim.fade(.65));x+=14;}
    };
    fact("Mass",massLabel(sim.mass),true);fact("Spin",fmt("%+.3f",sim.spin),true);
    fact("Radius",units(sim.view.r,2)+" M",false);
    transport(W*.5f,H-55);
    float r=W-30;
    tool({r-255,H-76,42,42},Icon::Focus,"Recenter camera  ·  R",[this]{resetView();});
    tool({r-204,H-76,42,42},Icon::Layers,"Observation layer  ·  V",[this]{setPane(Pane::Layers);},pane==Pane::Layers||sim.layer!=Layer::Thermal);
    button({r-151,H-77,151,44},"Parameters",Icon::Adjust,[this]{setPane(Pane::Parameters);},pane==Pane::Parameters,"Edit the system  ·  P");
    if(manual){
        Rect lock{31,97,144,35};
        button(lock,"Free flight",Icon::Move,[this]{key(SDL_SCANCODE_F,SDL_KMOD_NONE);},true,"Return to orbit  ·  F");
    }
}
void App::parameters(){
    Rect b{W-365,94,338,mode==Mode::Explore?711.f:634.f};
    panel(b);
    float x=b.x+21,y=b.y+29,w=b.w-42;
    ui.text("Parameters",x,y,19,white,Bold);
    tool({b.r()-49,y-17,34,34},Icon::Close,"Close  ·  P",[this]{pane=Pane::None;},false,false,18);
    ui.line(x,y+27,x+w,y+27,1,line);
    section(x,y+51,"Spacetime");
    auto metric=[&](float left,float extent,SV name,bool picked,double spin){
        Rect q{left,y+70,extent,34};
        ui.box(q,9,picked?Color(0x344149):hover(q)?Color(0x202832):soft);
        ui.text(name,q.mid(),13.5f,picked?aqua:secondary,Medium);
        hot(q,"",[this,spin]{sim.spin=spin;lastMove=total;});
    };
    metric(x,w*.41f,"Kerr",sim.spin!=0,sim.spin==0?.7:sim.spin);
    metric(x+w*.41f+6,w*.59f-6,"Schwarzschild",sim.spin==0,0);
    slider({x,y+119,w,43},"Mass",massLabel(sim.mass),std::log(sim.mass/3)/std::log(1.e10/3),
        [this](double u){sim.mass=3*std::pow(1.e10/3,u);},"Log scale in solar masses");
    slider({x,y+173,w,43},"Spin",fmt("%+.3f",sim.spin),.5+sim.spin/1.996,
        [this](double u){sim.spin=std::abs(u-.5)<.008?0:1.996*(u-.5);lastMove=total;},
        "a* = Jc / GM²   ·   Negative reverses the hole",true);
    ui.line(x,y+225,x+w,y+225,1,line);
    section(x,y+246,"Camera");
    if(mode!=Mode::Fall){
        double near=orbit::horizon(sim.spin)+.035;
        slider({x,y+264,w,43},"Radius",units(sim.view.r,2)+" M",std::log(sim.view.r/near)/std::log(250./near),
            [this,near](double u){sim.view.r=near*std::pow(250./near,u);lastMove=total;},"Distance in gravitational radii");
        slider({x,y+313,w,43},"Inclination",fmt("%.1f°",sim.view.theta/rad),sim.view.theta/pi,
            [this](double u){sim.view.theta=clamp(pi*u,.002,pi-.002);lastMove=total;},"Polar angle measured from the spin axis");
        slider({x,y+362,w,43},"Field of view",fmt("%.1f°",sim.view.fov/rad),(sim.view.fov/rad-6)/119.,
            [this](double u){sim.view.fov=(6+119*u)*rad;lastMove=total;},"Vertical field of view");
    }else{
        switcher({x,y+267,w,35},"Widen lens during descent",fall.autoLens,[this]{
            if(fall.autoLens)fall.look.fov=fallCamera().fov;
            fall.autoLens=!fall.autoLens;lastMove=total;
        });
        slider({x,y+317,w,43},"Field of view",fmt("%.1f°",shown.view.fov/rad),(shown.view.fov/rad-34)/211.,
            [this](double u){fall.look.fov=(34+211*u)*rad;fall.autoLens=false;lastMove=total;},"Vertical stereographic field of view");
        button({x,y+374,w,38},"Look behind",Icon::Swap,[this]{fall.look.yaw=wrapped(fall.look.yaw+pi);});
    }
    ui.line(x,y+420,x+w,y+420,1,line);
    switcher({x,y+426,w,34},"Accretion disc",sim.disk,[this]{sim.disk=!sim.disk;lastMove=total;},"Show or hide the disc  ·  B");
    if(mode==Mode::Explore){
        bool gas=sim.inAtmosphereMode();
        auto medium=[&](float left,float width,SV name,bool volume){
            Rect b{left,y+429,width,28};
            bool active=sim.disk&&(gas==volume);
            ui.box(b,7,active?Color(0x30444a):hover(b)?Color(0x28343d):soft);
            ui.text(name,b.mid(),12.6f,active?aqua:secondary,Medium);
            hot(b,volume?"Emission and absorption through a volume of gas  ·  M":"Opaque disc surface  ·  M",
                [this,volume]{
                    sim.atmosphere=volume;sim.layer=Layer::Thermal;sim.disk=true;
                    if(volume&&sim.heightScale==0)sim.heightScale=1.;
                    lastMove=total;
                });
        };
        medium(x+117,69,"Surface",false);
        medium(x+190,51,"Gas",true);
    }
    const float pitch=mode==Mode::Explore?36.f:45.f;
    const float track=mode==Mode::Explore?35.f:41.f;
    slider({x,y+464,w,track},"Outer radius",units(sim.outer,1)+" M",(sim.outer-12)/88.,
        [this](double u){sim.outer=12+u*88;if(shown.corona==0)sim.disk=true;lastMove=total;},"Inner edge follows the ISCO");
    slider({x,y+464+1*pitch,w,track},"Accretion rate",units(sim.edd*100,2)+" %",std::log(sim.edd/.001)/std::log(300.),
        [this](double u){sim.edd=.001*std::pow(300.,u);if(shown.corona==0)sim.disk=true;lastMove=total;},"Eddington fraction with ISCO efficiency");
    slider({x,y+464+2*pitch,w,track},"Turbulence",units(sim.turbulence,2),sim.turbulence/2.,
        [this](double u){sim.turbulence=u*2.;},"Contrast of sheared density and heating fluctuations");
    if(mode==Mode::Explore){
        const bool limited=1.5*sim.edd*sim.heightScale/disk::efficiency(sim.spin)>.75*disk::isco(sim.spin);
        Str label=sim.heightScale==0.?"Thin":units(sim.heightScale,2)+"×"+(limited?"  ·  capped":"");
        slider({x,y+464+3*pitch,w,track},"Disc height",label,sim.heightScale*.5,
            [this](double u){sim.heightScale=u<.01?0:2*u;sim.disk=true;lastMove=total;},
            "Scales the pressure height. Zero gives an equatorial plane.");
        slider({x,y+464+4*pitch,w,track},"Gas optical depth",sim.inAtmosphereMode()?units(sim.gas,2):"Off",sim.gas/3.,
            [this](double u){
                sim.gas=u<.005?0:3*u;sim.atmosphere=true;
                if(sim.heightScale==0)sim.heightScale=1.;
                sim.disk=true;sim.layer=Layer::Thermal;lastMove=total;
            },"Reference optical depth through the disc. Zero makes the gas transparent.");
        slider({x,y+464+5*pitch,w,track},"Corona",sim.corona==0.?"Off":units(100*sim.corona,2)+"×",
            std::log1p(1000*sim.corona)/std::log(2001.),
            [this](double u){sim.corona=u<.01?0:.001*std::expm1(u*std::log(2001.));sim.layer=Layer::Thermal;},
            "Optically thin emission in the thermal view. Turn off the disc to isolate it.");
    }
}
void App::preferences(){
    Rect b{W-365,94,338,698};
    panel(b);
    float x=b.x+21,y=b.y+30,w=b.w-42;
    ui.text("Display",x,y,19,white,Bold);
    tool({b.r()-49,y-17,34,34},Icon::Close,"Close",[this]{pane=Pane::None;},false,false,18);
    ui.line(x,y+28,x+w,y+28,1,line);
    section(x,y+54,"Ray tracing");
    SV labels[]={"Adaptive","Native","Precision"};
    for(int j=0;j<3;++j){
        Rect q{x+j*(w+5)/3,y+76,(w-10)/3,34};
        bool a=j==int(quality);
        ui.box(q,9,a?Color(0x344149):hover(q)?Color(0x202832):soft);
        ui.text(labels[j],q.mid(),13,a?aqua:secondary,Medium);
        hot(q,"",[this,j]{quality=Quality(j);read.scale=1;});
    }
    ui.text(quality==Quality::Adaptive?"Targets 60 fps. Refines detail at rest.":quality==Quality::Native?
        "One ray per display pixel during motion.":"4 rays per pixel up to 4K. Finer ray steps.",x,y+131,12.5,secondary);
    switcher({x,y+149,w,35},"Vertical sync",vsync,[this]{if(SDL_GL_SetSwapInterval(vsync?0:1))vsync=!vsync;else hint("Display controls vertical sync");});
    switcher({x,y+185,w,35},"Performance monitor",perf,[this]{perf=!perf;},"Show hardware telemetry  ·  F3");
    switcher({x,y+221,w,35},"Framing guides",grid,[this]{grid=!grid;},"Draw a rule-of-thirds grid  ·  G");
    switcher({x,y+257,w,35},"Follow frame dragging",follow,[this]{follow=!follow;},"Evolve azimuth at the local ZAMO rate");
    ui.line(x,y+305,x+w,y+305,1,line);
    section(x,y+329,"Photometry");
    slider({x,y+351,w,43},"Exposure",fmt("%+.1f EV",sim.exposure),(sim.exposure+6)/10,
        [this](double u){sim.exposure=-6+10*u;},"Display exposure in stops");
    slider({x,y+402,w,43},"Sky brightness",units(sim.sky,2)+"×",sim.sky/5,
        [this](double u){sim.sky=5*u;},"NASA deep star map");
    slider({x,y+453,w,43},"Optical scatter",fmt("%.1f %%",sim.optics*45),sim.optics,
        [this](double u){sim.optics=u;},"Energy spread by the camera point spread function");
    slider({x,y+504,w,43},"Thermal palette",fmt("%.0f K",sim.paletteK),(sim.paletteK-2300)/6700.,
        [this](double u){sim.paletteK=std::round((2300+6700*u)/10)*10;},
        "False-color scale only. V selects the physical visible spectrum.");
    ui.line(x,y+560,x+w,y+560,1,line);
    ui.text(renderer.cuda?"NVIDIA CUDA":"OpenGL 4.1",x,y+586,13,aqua,Medium);
    ui.text(fmt("%d × %d",width,height),x+w,y+586,13,white,Mono,Right);
    button({x,y+612,w,40},"Hide interface",Icon::Hide,[this]{hud=false;pane=Pane::None;} ,false,"H to restore controls");
}
void App::presets(){
    Rect b{26,H-655,337,512};
    panel(b);
    section(b.x+20,b.y+26,"System presets");
    const char* names[]={"Galactic center","Stellar remnant","Giant elliptical","Extreme Kerr","Retrograde disc","Bare Schwarzschild",
                         "Transparent plasma","Above the disc","Photon rings"};
    const char* desc[]={"4.3 million solar masses","10 solar masses   /   no spin","6.5 billion solar masses","ISCO near the horizon","Opposing angular momenta","Starlight only",
                        "See through the radiating gas","Grazing view over the near side","Almost edge-on   /   88.3°"};
    for(int i=0;i<int(std::size(names));i++){
        Rect item{b.x+9,b.y+47+i*50.f,b.w-18,49};
        if(hover(item))ui.box(item,10,soft);
        ui.text(names[i],item.x+12,item.y+14,14.5f,white,Medium);
        ui.text(desc[i],item.x+12,item.y+34,12.5f,muted);
        ui.icon(Icon::Right,{item.r()-16,item.cy()},15,hover(item)?aqua:muted);
        hot(item,"",[this,i]{preset(i);});
    }
}
void App::playback(){
    int n=mode==Mode::Fall?7:10;
    float w=243,h=n*31+90;
    Rect b{mode==Mode::Fall?W-278:W*.5f-w*.5f,H-h-(mode==Mode::Fall?163:96),w,h};
    panel(b);
    section(b.x+18,b.y+25,mode==Mode::Fall?"Replay speed":"Simulation rate");
    for(int i=0;i<n;i++){
        Rect item{b.x+9,b.y+46+i*31.f,w-18,30};
        bool active=i==(mode==Mode::Fall?(proper?6:speed):rate);
        if(hover(item)||active)ui.box(item,8,active?aqua.fade(.08):soft);
        Str name=mode==Mode::Fall?(i==6?"Proper clock  ·  L":units(speeds[i])+"×"):units(rates[i])+" M/s";
        ui.text(name,item.x+11,item.cy(),13.5,active?aqua:white,Mono);
        if(active)ui.icon(Icon::Check,{item.r()-17,item.cy()},15,aqua,2.2);
        hot(item,mode==Mode::Fall&&i==6?"Real duration. A stellar plunge can finish within one frame.  ·  L":"",
            [this,i]{
                if(mode==Mode::Fall){proper=i==6;if(!proper)speed=i;}
                else rate=i;
                pane=Pane::None;
            });
    }
    ui.text(mode==Mode::Fall?("Local fall   "+durationLabel(fall.plunge.duration()*orbit::massSeconds(sim.mass))):("1 M = "+durationLabel(orbit::massSeconds(sim.mass))),
        b.x+19,b.b()-20,12.4f,secondary);
}
void App::layers(){
    Rect b{W-294,H-386,264,283};
    if(mode==Mode::Lab)b.x=W-railWidth()-307;
    if(dualView())b.y=166;
    panel(b);
    section(b.x+19,b.y+26,"Observation layer");
    constexpr int sequence[]={0,5,1,2,3,4};
    for(int j=0;j<int(std::size(sequence));j++){
        const int i=sequence[j];
        Rect q{b.x+9,b.y+47+37.f*j,b.w-18,35};
        if(i==int(sim.layer)||hover(q))ui.box(q,9,soft);
        Icon icons[]={Icon::Sun,Icon::Swap,Icon::Aperture,Icon::Layers,Icon::Clock,Icon::Eye};
        ui.icon(icons[i],{q.x+19,q.cy()},17,i==int(sim.layer)?aqua:secondary);
        ui.text(layersText[i],q.x+38,q.cy(),14,white,Medium);
        if(i==int(sim.layer))ui.icon(Icon::Check,{q.r()-19,q.cy()},16,aqua,2);
        hot(q,"",[this,i]{sim.layer=Layer(i);pane=Pane::None;});
    }
}
void App::legend(){
    if(sim.layer==Layer::Thermal)return;
    float x=31,y=mode==Mode::Fall?202:manual?151:99;
    Rect b{x,y,264,87};
    panel(b,12);
    ui.text(layersText[int(sim.layer)],x+15,y+20,14,white,Medium);
    if(sim.layer==Layer::Visible){
        ui.text("360–830 nm   /   CIE 1931",x+15,y+45,12.6f,aqua,Mono);
        ui.text("Blackbody disc, relative exposure",x+15,y+66,12.1f,secondary);
        return;
    }
    const char* labels[][3]={{"","",""},{"g ≤ 0.37","1.00","≥ 1.48"},{"0 K","½ peak","Peak T"},{"","",""},{"0 M","50 M","≥ 100 M"}};
    int n=int(sim.layer);
    ui.quad({x+15,y+39,234,8},2,white,0,4+n);
    if(sim.layer==Layer::Order){
        const char* orderLabels[]={"0","1","2","3+"};
        for(int j=0;j<4;j++)
            ui.text(orderLabels[j],x+15+(j+.5f)*58.5f,y+65,12,secondary,Mono,Center);
        return;
    }
    for(int j=0;j<3;j++){
        Str label=labels[n][j];
        if(n==2&&j==2)label=scientific(disk::temperature(renderer.table.peak,sim.mass,sim.edd,sim.spin),1)+" K";
        ui.text(label,x+15+j*117.f,y+65,11.5f,secondary,Mono,Justify(j));
    }
}
void App::help(){
    Rect b{(W-792)/2,(H-573)/2,792,573};
    ui.box({0,0,W,H},0,Color(0x010308,.64));
    hot({0,0,W,H},"",[this]{pane=Pane::None;});
    panel(b,22);
    float x=b.x+31,y=b.y+38;
    ui.logo({x+15,y},33,white);
    ui.text("Field guide",x+47,y,21,white,Bold);
    tool({b.r()-57,b.y+19,38,38},Icon::Close,"Close  ·  Esc",[this]{pane=Pane::None;},false,false);
    ui.line(x,y+34,b.r()-31,y+34,1,line);
    auto row=[&](int n,SV name,SV keys){
        float yy=y+97+n*31;
        ui.text(name,x,yy,13.5f,secondary);
        ui.text(keys,x+315,yy,13.4f,white,Medium,Right);
    };
    section(x,y+63,"Camera and controls");
    row(0,"Change mode","1    2    3");
    row(1,"Orbit / look around","Drag / Right drag");
    row(2,"Dolly / change lens","Wheel / Ctrl + wheel");
    row(3,"Move / rise / descend","W A S D   /   E Q");
    row(4,"Boost / roll","Shift   /   Z X");
    row(5,"Free flight / look back in Fall","F");
    row(6,"Play or pause / rate","Space   /   − +");
    row(7,"Parameters / gas / recenter","P   /   M   /   R");
    row(8,"Disc / layer / orbit / flyby","B   /   V   /   O   /   J");
    row(9,"Interface / guides / critical curve","H   /   G   /   C");
    row(10,"Performance / fullscreen","F3   /   F11");
    row(11,"Frame / with HUD / CSV","F12   /   Shift + F12   /   F9");
    row(12,"Close panel / exit","Esc");
    ui.line(x+347,y+59,x+347,b.b()-39,1,line);
    x+=380;
    section(x,y+63,"Reading the instruments");
    auto paragraph=[&](int j,SV title,std::initializer_list<SV> lines){
        float yy=y+98+j*112;
        ui.text(title,x,yy,15,aqua,Medium);
        yy+=26;
        for(auto str:lines){ui.text(str,x,yy,13.2f,secondary);yy+=19;}
    };
    paragraph(0,"Natural units",{"Distance M is GM/c². Time M is GM/c³.","Changing mass scales lengths and clocks.","The same view in M preserves the shadow."});
    paragraph(1,"Light and color",{"M switches between gas and a surface.","Gas emits and absorbs light along each ray.","V cycles surface layers, including visible light."});
    paragraph(2,"Fall",{"Press T to compare clocks or L for real time.","The telescope can receive only light emitted","before the plunge crosses the horizon."});
    paragraph(3,"Science Lab",{"Pick a ray and rotate the path plot. Study","orbits and light cones. In Echoes, drag the","light curve to move the orbiting emitter."});
}
void App::diagnostics(){
    float y=(sim.layer==Layer::Thermal?96.f:200.f)+(mode==Mode::Fall?106.f:manual?48.f:0.f);
    Rect b{29,y,296,shown.hasGas()?360.f:334.f};
    panel(b,14);
    auto& card=renderer.hw;
    float x=b.x+17,w=b.w-34;
    section(x,y+23,renderer.cuda?"CUDA  /  OpenGL":"OpenGL");
    tool({b.r()-38,y+8,29,29},Icon::Close,"Close  ·  F3",[this]{perf=false;},false,false,16);
    auto deviceText=[&](Str text,float top,float size,Color color){
        if(ui.width(text,size,Medium)>w){
            while(!text.empty()&&ui.width(text+"…",size,Medium)>w){
                size_t offset=text.size()-1;
                while(offset&&(static_cast<unsigned char>(text[offset])&0xc0)==0x80)--offset;
                text.resize(offset);
            }
            text+="…";
        }
        ui.text(text,x,top,size,color,Medium);
    };
    deviceText(card.name,y+49,13.5,white);
    deviceText("Driver  "+card.driver,y+69,12,muted);
    y+=20;
    ui.text(read.fps?fmt("%.1f",read.fps):"—",x,y+87,26,white,Medium);
    ui.text("FPS",x+81,y+90,11,muted,Bold,Left,1.2);
    float prevX=0,prevY=0;int i=0;
    for(auto ms:read.times){
        float gx=x+125+(i++)*.995f,gy=y+103-std::min(40.f,ms);
        if(prevX)ui.line(prevX,prevY,gx,gy,1.24,aqua);
        prevX=gx;prevY=gy;
    }
    setting(x,y+125,w,"Frame",read.frameMs?fmt("%.2f ms",read.frameMs):"—");
    const auto& stats=renderer.stats;
    Str gridSize=fmt("%d × %d",active.width,active.height);
    if(stats.samples>1)gridSize+=fmt("  ·  %d×",stats.samples);
    else if(stats.progress>0&&stats.progress<1)gridSize+=fmt("  ·  %.0f%%",stats.progress*100);
    setting(x,y+151,w,"Ray grid",gridSize);
    setting(x,y+177,w,"Primary rays",renderer.stats.traced?(read.ray?fmt("%.2f ms",read.ray):"—"):"Cached",aqua);
    setting(x,y+203,w,"Lighting",read.light?fmt("%.2f ms",read.light):"—");
    setting(x,y+229,w,"GPU load",card.gpu<0?"Unavailable":fmt("%d %%   %d °C",card.gpu,card.temp));
    setting(x,y+255,w,"App VRAM",card.appUsed?fmt("%d MiB",card.appUsed):"Unavailable",aqua);
    setting(x,y+281,w,"Device VRAM",card.vram?fmt("%d / %d MiB",card.used,card.vram):"Unavailable");
    if(shown.hasGas()){
        auto& held=renderer.still;
        const bool building=held.valid&&!held.ready&&held.rows>0;
        Str detail=building?fmt("Refining  ·  %d%%",100*held.rows/renderer.cloud.h):
            fmt("%d × %d",renderer.cloud.w,renderer.cloud.h);
        setting(x,y+307,w,held.ready?"Gas grid  ·  held":"Gas grid",detail);
    }
}
void App::compose(){
    if(critical&&mode!=Mode::Fall)criticalCurve();
    if(grid){
        for(int n=1;n<=2;n++){
            ui.line(0,H*n/3,W,H*n/3,.8f,white.fade(.22));
            ui.line(W*n/3,0,W*n/3,H,.8f,white.fade(.22));
        }
        ui.ring({center(),H/2},6,white.fade(.6),.8f);
    }
    header();
    switch(mode){
        case Mode::Explore:explore();break;
        case Mode::Fall:falling();break;
        case Mode::Lab:laboratory();break;
    }
    legend();
    if(perf)diagnostics();
    switch(pane){
        case Pane::Parameters:parameters();break;
        case Pane::Settings:preferences();break;
        case Pane::Presets:presets();break;
        case Pane::Help:help();break;
        case Pane::Playback:playback();break;
        case Pane::Layers:layers();break;
        default:break;
    }
    if(total<toastEnd&&pane!=Pane::Help){
        float t=std::min(1.,(toastEnd-total)*4.);
        Rect b{0,94,ui.width(toast,13,Medium)+34,34};b.x=center()-b.w*.5f;
        ui.box(b,17,Color(0x090f15,.96f*t));ui.outline(b,17,line.fade(t));
        ui.text(toast,b.mid(),13,white.fade(t),Medium);
    }
    if(!hidden){
        Hot* current=nullptr;
        for(auto it=areas.rbegin();it!=areas.rend();++it)if(it->box.has(mouse)){current=&*it;break;}
        auto target=current&&current->action?hand:
            (!current&&mode==Mode::Lab&&lab.tab==Instrument::Ray?crosshair:SDL_GetDefaultCursor());
        if(target&&target!=SDL_GetCursor())SDL_SetCursor(target);
        if(current&&!current->tip.empty()&&total-hoveredAt>.46&&drag==Drag::None){
            float w=ui.width(current->tip,12.3f,Medium)+25;
            float y=current->box.b()+10;
            if(y>H-48||mouse.y>H*.72f)y=current->box.y-42;
            Rect q{clamp(current->box.cx()-w*.5f,16.f,W-16-w),y,w,32};
            ui.box(q,8,Color(0x0c1017,.99f));ui.outline(q,8,line);
            ui.text(current->tip,q.mid(),12.3f,white,Medium);
        }
    }
}
}
