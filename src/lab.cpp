#include "app.hpp"
#include "geodesic.cuh"
#include "critical.hpp"
#include <chrono>
#include <iomanip>
#include <limits>

namespace umbra {
using namespace palette;
namespace {
struct Sample {
    double r,theta,phi,delay;
    V position(double a) const {
        return {std::sin(theta)*(r*std::cos(phi)-a*std::sin(phi)),
                std::sin(theta)*(r*std::sin(phi)+a*std::cos(phi)),r*std::cos(theta)};
    }
};
struct Ray {
    std::vector<Sample> path;
    gr::Hit<double> hit{};
    Ray(const Scene& s,double x,double y,double h=.026){
        auto& v=s.view;
        auto eye=gr::camera(v.r,s.spin,v.theta,v.phi,v.rain);
        auto dir=v.axes().sight(x,y);
        path.reserve(320);
        hit=gr::trace(eye,{dir.x,dir.y,dir.z},disk::isco(s.spin),
            s.disk?s.outer:0.,h,2800,[&](double r,double th,double ph,double t){
                path.push_back({r,th,ph,t});
            });
    }
};
constexpr Color colors[]={danger,warm,aqua,muted};
const char* kind[]={"Captured","Disc","Sky","Step limit"};
bool clip(Point& a,Point& b,Rect r){
    Point d=b-a;
    float low=0,high=1;
    auto cut=[&](float p,float q){
        if(p==0)return q>=0;
        float z=q/p;
        if(p<0)low=std::max(z,low);else high=std::min(z,high);
        return low<=high;
    };
    if(!cut(-d.x,a.x-r.x)||!cut(d.x,r.r()-a.x)||!cut(-d.y,a.y-r.y)||!cut(d.y,r.b()-a.y))return false;
    b=a+d*high;a=a+d*low;
    return true;
}
void lineIn(Canvas& u,Point a,Point b,Rect r,float t,Color col){
    if(clip(a,b,r))u.line(a,b,t,col);
}
void plotBounds(Canvas& u,Rect b){
    u.box(b,11,Color(0x060a10));u.outline(b,11,line,.9);
}
}
void App::criticalCurve(){
    const auto& v=shown.view;
    const CriticalCurve curve(v.r,shown.spin,v.theta);
    auto frame=v.axes();
    Rect view{10,79,2*center()-20,H-180};
    Point prev{},anchor{};
    bool connected=false,found=false;
    float best=1.e9f;
    // Project through the current lens. A section behind the camera
    // never joins a section at the opposite edge of the viewport.
    constexpr int steps=640;
    for(int i=0;i<=steps;i++){
        auto d=curve.at(i*(2*pi/steps)).direction;
        const double z=dot(d,frame.forward);
        if(z<1.e-5){connected=false;continue;}
        float f=float((H*.5)/(frame.tanHalf*z));
        Point at{center()+f*float(dot(d,frame.right)),H*.5f-f*float(dot(d,frame.up))};
        if(connected&&i%8<5){
            lineIn(ui,prev,at,view,3.9f,ink.fade(.68f));
            lineIn(ui,prev,at,view,1.55f,aqua);
        }
        prev=at;connected=true;
        float cost=sq(at.x-center()+H*.22f)+sq(at.y-H*.32f);
        if(cost<best&&view.pad(50).has(at)&&at.x>199&&at.y>150){
            anchor=at;best=cost;found=true;
        }
    }
    if(found){
        Rect label{anchor.x-177,anchor.y-55,139,30};
        Point tip{anchor.x-24,label.cy()};
        ui.line(anchor,tip,3.2,ink);ui.line(tip,{label.r(),tip.y},3.2,ink);
        ui.line(anchor,tip,1.15,aqua);ui.line(tip,{label.r(),tip.y},1.15,aqua);
        ui.dot(anchor,4,ink);ui.dot(anchor,2.6f,aqua);
        ui.box(label,8,Color(0x051117,.95f));
        ui.text("Critical curve   ·   C",label.mid(),12.3f,aqua,Medium);
        hot(label,"Vacuum capture boundary. Turn off the disc with B.",[this]{critical=false;});
    }
}
void writePhotonCSV(const fs::path& file,const Scene& s,double x,double y){
    Ray ray(s,x,y,.009);
    if(!file.parent_path().empty())fs::create_directories(file.parent_path());
    std::ofstream out(file);
    out<<"r_M,theta_rad,phi_KS_rad,t_lookback_M,x_KS_M,y_KS_M,z_KS_M,spin,mass_solar,E,Lz_M,Q_M2\n";
    out<<std::setprecision(16);
    for(auto& node:ray.path){
        V p=node.position(s.spin);
        out<<node.r<<','<<node.theta<<','<<node.phi<<','<<node.delay<<','<<p.x<<','<<p.y<<','<<p.z<<','
           <<s.spin<<','<<s.mass<<','<<ray.hit.E<<','<<ray.hit.L<<','<<ray.hit.Q<<'\n';
    }
    if(!out.flush())throw std::runtime_error("Could not write the CSV file.");
}
void App::exportRay(){
    try{
        auto t=std::chrono::system_clock::now().time_since_epoch();
        auto file=exports/("Ray-"+std::to_string(std::chrono::duration_cast<std::chrono::milliseconds>(t).count())+".csv");
        writePhotonCSV(file,shown,lab.x,lab.y);
        hint("Trajectory saved to Pictures / Umbra");
    }catch(const std::exception&){hint("Could not save the trajectory");}
}
void App::rayPlot(Rect b){
    Ray ray(shown,lab.x,lab.y);
    auto& hit=ray.hit;
    Color highlight=colors[hit.kind];
    Point marker{center()+float(lab.x)*H*.5f,(1.f-float(lab.y))*H*.5f};
    if(marker.x>10&&marker.x<center()*2-10&&marker.y>78&&marker.y<H-105){
        ui.ring(marker,11,Color(0,.8),3.5);
        ui.ring(marker,11,white,1.65f);
        ui.dot(marker,2.2,ink);ui.dot(marker,1.35,white);
        Rect tag{marker.x+21,marker.y-16,109,32};
        if(tag.r()>center()*2-12)tag.x=marker.x-129;
        ui.box(tag,8,Color(0x090e15,.92f));ui.dot({tag.x+14,tag.cy()},3,highlight);
        ui.text(kind[hit.kind],tag.x+25,tag.cy(),12.7f,white,Medium);
    }
    auto drawChart=[&](Rect q){
        plotBounds(ui,q);
        Rect bounds=q.pad(8);
        double spin=shown.spin,phi=shown.view.phi+lab.angle;
        double scale=std::min(bounds.h*.64,bounds.w*.40)/std::max(12.,std::min(38.,shown.view.r*.69));
        auto proj=[&](V p){
            double x=std::cos(phi)*p.x+std::sin(phi)*p.y;
            double y=-std::sin(phi)*p.x+std::cos(phi)*p.y;
            double z=std::sin(lab.elevation)*x-std::cos(lab.elevation)*p.z;
            return Point{bounds.cx()+float(y*scale),bounds.cy()+float(z*scale)};
        };
        auto circle=[&](double radius,Color color,float weight){
            Point prev{};
            for(int i=0;i<=96;i++){
                double a=i*2*pi/96;
                auto at=proj({radius*std::cos(a),radius*std::sin(a),0});
                if(i)lineIn(ui,prev,at,bounds,weight,color);
                prev=at;
            }
        };
        for(int i=0;i<12;i++){
            double f=i*pi/12;
            lineIn(ui,proj({80*std::cos(f),80*std::sin(f),0}),proj({-80*std::cos(f),-80*std::sin(f),0}),
                bounds,.7f,Color(0x263342));
        }
        for(int r=5;r<=50;r+=5)circle(r,Color(0x253442),.65f);
        if(sim.disk){
            circle(std::hypot(orbit::isco(spin),spin),warm.fade(.57),1.2);
            circle(std::hypot(sim.outer,spin),warm.fade(.52),1.2);
        }
        auto curve=[&](const Ray& path,Color c,float weight){
            Point prev{};int n=0;
            for(auto& z:path.path){
                Point v=proj(z.position(spin));
                if(n++)lineIn(ui,prev,v,bounds,weight,c);
                prev=v;
            }
        };
        if(lab.fan){
            for(int i=-6;i<=6;++i){
                if(!i)continue;
                Ray nearby(shown,lab.x+.070*i,lab.y,.064);
                curve(nearby,colors[nearby.hit.kind].fade(.28f),.86f);
            }
        }
        float rp=float(std::hypot(orbit::horizon(spin),spin)*scale);
        ui.dot(bounds.mid(),rp,Color(0x030406));ui.ring(bounds.mid(),rp,muted,1.15f);
        curve(ray,highlight,1.8f);
        if(!ray.path.empty()){
            Point start=proj(ray.path.front().position(spin));
            Point end=proj(ray.path.back().position(spin));
            if(bounds.has(start))ui.dot(start,4,white);
            if(bounds.has(end)){ui.dot(end,5,ink);ui.dot(end,3.3f,highlight);}
        }
        ui.text("KS  /  3D",q.x+12,q.y+16,10.7f,secondary,Mono);
        ui.text("Drag to rotate",q.x+12,q.b()-16,11.3f,secondary,Medium);
        grab(q,"",[this,q,angle=lab.angle,el=lab.elevation](float mx,float my){
            lab.angle=angle+4.*(mx-initial.x)/q.w;lab.elevation=clamp(el+3.*(my-initial.y)/q.h,-1.54,1.54);});
        tool({q.r()-40,q.y+6,33,33},lab.expand?Icon::Contract:Icon::Expand,"Enlarge projection",[this]{lab.expand=!lab.expand;},false,true,15);
    };
    drawChart({b.x,b.y,b.w,217});
    float x=b.x,y=b.y+244,w=b.w;
    ui.dot({x+4,y},3.3f,highlight);ui.text(kind[hit.kind],x+17,y,15,white,Medium);
    ui.text(fmt("%d steps",hit.steps),x+w,y,12.2f,muted,Mono,Right);
    if(hit.kind==1){
        setting(x,y+34,w,"Emission radius",fmt("%.4f M",hit.r));
        setting(x,y+61,w,"Travel time",durationLabel(hit.dt*orbit::massSeconds(sim.mass)));
        setting(x,y+88,w,"Image order",fmt("%d",hit.order));
    }else if(hit.kind==2){
        setting(x,y+34,w,"Escape latitude",fmt("%+.2f°",std::asin(hit.sky.z)/rad));
        setting(x,y+61,w,"Escape azimuth",fmt("%+.2f°",std::atan2(hit.sky.y,hit.sky.x)/rad));
        setting(x,y+88,w,"Plane crossings",fmt("%d",hit.order));
    }else{
        setting(x,y+34,w,"Event horizon",fmt("%.4f M",orbit::horizon(sim.spin)));
        setting(x,y+61,w,"Light source","None");
        setting(x,y+88,w,"Plane crossings",fmt("%d",hit.order));
    }
    setting(x,y+115,w,"Frequency ratio  g",hit.g>0?fmt("%.5f",hit.g):"—",hit.g>1?aqua:warm);
    setting(x,y+142,w,"Energy  E",fmt("%.5f",hit.E));
    setting(x,y+169,w,"Axial momentum  Lz",fmt("%+.4f M",hit.L));
    setting(x,y+196,w,"Carter constant  Q",fmt("%.4f M²",hit.Q));
    if(hit.kind==1){
        double t=disk::temperature(disk::flux(hit.r,sim.spin),sim.mass,sim.edd,sim.spin);
        setting(x,y+223,w,"Mean disc temperature",scientific(t,3)+" K",warm);
    }
    ui.line(x,y+245,x+w,y+245,.9f,line);
    switcher({x,y+248,w,34},"Neighboring rays",lab.fan,[this]{lab.fan=!lab.fan;});
    switcher({x,y+282,w,34},"Critical curve",critical,[this]{critical=!critical;},
        "Vacuum capture boundary from spherical photon orbits  ·  C");
    button({x,y+327,w,39},"Export trajectory",Icon::Export,[this]{exportRay();},false,"Save the selected ray as CSV  ·  F9");
    if(lab.expand){
        Rect q{26,92,center()*2-48,H-185};
        ui.box(q.pad(-4),14,Color(0x030508,.94f));drawChart(q);
    }
}
void App::orbitPlot(Rect b){
    double a=sim.spin,rp=orbit::horizon(a),ip=orbit::isco(a,lab.dir),ph=orbit::photon(a,lab.dir);
    double low=ph+.0005;
    double r=lab.radius=clamp(lab.radius,low,36.);
    double tg=orbit::massSeconds(sim.mass);
    Rect q{b.x,b.y,b.w,206};
    plotBounds(ui,q);
    double scale=87/std::max({r,ip,ph,9.});
    Point p{q.cx(),q.cy()};
    for(int i=1;i<=4;++i)ui.ring(p,22*i,Color(0x212c39),.7);
    for(int i=0;i<6;++i){
        Point v{float(std::cos(i*pi/6)*93),float(std::sin(i*pi/6)*93)};
        ui.line(p-v,p+v,.64f,Color(0x263443));
    }
    ui.dot(p,float(rp*scale),Color(0x010204));ui.ring(p,float(rp*scale),muted,.9f);
    ui.ring(p,float(ph*scale),Color(0x917fc1),1);
    ui.ring(p,float(ip*scale),warm,1.25f);
    ui.ring(p,float(r*scale),aqua,1.55f);
    double angle=-shown.time*orbit::omega(r,a,lab.dir);
    Point body=p+Point{float(std::cos(angle)),float(std::sin(angle))}*float(r*scale);
    ui.dot(body,7,Color(0x0e1820));ui.dot(body,4.2f,white);
    ui.text("ISCO",q.x+12,q.y+17,11.5,warm,Mono);
    ui.text("Photon",q.x+12,q.y+34,11.5,Color(0xbda1f2),Mono);
    ui.text("r / M",q.r()-12,q.b()-15,11.5,muted,Mono,Right);
    float x=b.x,w=b.w,y=q.b()+14;
    for(int j=0;j<2;j++){
        int d=j?-1:1;
        Rect box{x+j*(w+6)*.5f,y,(w-6)*.5f,34};
        bool on=d==lab.dir;
        ui.box(box,9,on?Color(0x263c45):hover(box)?Color(0x293039):soft);
        ui.text(j?"−φ  Clockwise":"+φ  Counterclockwise",box.mid(),12.6f,on?aqua:secondary,Medium);
        hot(box,"Change the sign of orbital motion",[this,d]{lab.dir=d;});
    }
    y+=51;
    slider({x,y,w,43},"Circular radius",fmt("%.3f M",r),std::log(r/low)/std::log(36./low),[this,low](double u){
        lab.radius=low*std::pow(36./low,u);
    },"Starts outside the equatorial photon orbit");
    y+=67;
    bool stable=r>=ip;
    ui.dot({x+3,y},3,stable?mint:danger);
    ui.text(stable?"Stable orbit":"Radially unstable",x+15,y,14,stable?mint:danger,Medium);
    if(a!=0)ui.text(lab.dir*a>0?"Prograde":"Retrograde",x+w,y,12.5,muted,Regular,Right);
    setting(x,y+34,w,"ISCO",fmt("%.4f M",ip),warm);
    setting(x,y+61,w,"Photon orbit",fmt("%.4f M",ph),Color(0xbda1f2));
    setting(x,y+88,w,"Period at infinity",durationLabel(orbit::period(r,a,lab.dir)*tg));
    setting(x,y+115,w,"Clock ratio  dτ/dt",fmt("%.5f",orbit::properFactor(r,a,lab.dir)),aqua);
    setting(x,y+142,w,"Specific energy",fmt("%.5f",orbit::energy(r,a,lab.dir)));
    setting(x,y+169,w,"Specific momentum",fmt("%+.4f M",orbit::angularMomentum(r,a,lab.dir)));
    setting(x,y+196,w,"Frame dragging",scientific(orbit::frameDrag(r,a)/tg,3)+" rad/s");
    setting(x,y+223,w,"Radial frequency",stable?scientific(std::sqrt(std::max(0.,orbit::radialFrequencySquared(r,a,lab.dir)))/(2*pi*tg),3)+" Hz":"Imaginary");
}
void App::spacetimePlot(Rect b){
    double a=sim.spin,rp=orbit::horizon(a),rm=orbit::innerHorizon(a);
    Rect q{b.x,b.y,b.w,285};
    plotBounds(ui,q);
    Rect g{q.x+34,q.y+24,q.w-49,q.h-55};
    auto at=[&](double r,double t){return Point{g.x+float(r/8)*g.w,g.cy()-float(t/12)*g.h};};
    auto slope=[&](double r){return (r*r-2*r+a*a)/(r*r+2*r+a*a);};
    lab.lightRadius=clamp(lab.lightRadius,rm+.006,7.99);
    double r=lab.lightRadius;
    float xe=at(rp,0).x,xi=at(rm,0).x;
    ui.box({g.x,g.y,xi-g.x,g.h},0,Color(0x111215));
    ui.box({xi,g.y,xe-xi,g.h},0,Color(0x301d19,.73f));
    for(int i=0;i<=8;++i){
        Point p=at(i,-6);ui.line(p,at(i,6),.72f,Color(0x25303c));
        if(!(i%2))ui.text(fmt("%d",i),p.x,g.b()+14,11,secondary,Mono,Center);
    }
    for(int i=-6;i<=6;i+=2){
        Point p=at(0,i);ui.line(p,at(8,i),.72f,i==0?dim:Color(0x25303c));
        ui.text(fmt("%d",i),g.x-7,p.y,10.5,secondary,Mono,Right);
    }
    auto light=[&](double d,bool outgoing,Color col,float weight){
        for(int direction:{-1,1}){
            double x=d,t=0,dt=.06*direction;
            for(int j=0;j<100&&x>rm&&x<=8;++j){
                double v=slope(x),m=slope(x+.5*dt*v),n=slope(x+.5*dt*m),f=slope(x+dt*n);
                double next=x+dt*(outgoing?(v+2*m+2*n+f)/6:-1.);
                if(next<=rm)next=rm;
                lineIn(ui,at(x,t),at(next,t+dt),g,weight,col);x=next;t+=dt;
            }
        }
    };
    for(double d=1;d<8;d+=1.)if(d>rm)light(d,true,aqua.fade(.21),.85f);
    for(double d=1;d<8;d+=2.)if(d>rm)light(d,false,muted.fade(.32),.82f);
    ui.line(at(rp,-6),at(rp,6),1.4f,warm);
    light(r,false,secondary,1.6);light(r,true,aqua,1.9);
    ui.dot(at(r,0),5.4,ink);ui.dot(at(r,0),3.2f,white);
    ui.text("t / M",q.x+12,q.y+12,11.4f,secondary,Mono);
    ui.text("r / M",q.r()-11,q.y+12,11.4f,secondary,Mono,Right);
    ui.text("r+",xe+6,q.y+12,11.5f,warm,Mono);
    grab(q,"Select the emission radius",[this,g,rm](float x,float){
        lab.lightRadius=clamp(8.*(x-g.x)/g.w,rm+.006,7.99);
    });
    float x=b.x,y=q.b()+19,w=b.w;
    slider({x,y,w,44},"Emission radius",fmt("%.3f M",r),(r-rm-.006)/(7.99-rm-.006),
        [this,rm](double u){lab.lightRadius=mix(rm+.006,7.99,u);});
    y+=68;
    setting(x,y,w,"Event horizon",fmt("%.4f M",rp),warm);
    setting(x,y+28,w,"Outgoing  dr/dt",fmt("%+.4f",slope(r)),aqua);
    setting(x,y+56,w,"Ingoing  dr/dt","−1.0000");
    setting(x,y+84,w,"Equatorial static limit","2.0000 M");
    ui.line(x,y+107,x+w,y+107,1,line);
    ui.text(r>rp?"Outgoing light can escape":"Both rays move inward",x,y+134,14.5f,r>rp?aqua:warm,Medium);
    ui.text("Principal null rays in ingoing Kerr–Schild",x,y+164,13,secondary);
    ui.text("coordinates. Time increases upward. The",x,y+184,13,secondary);
    ui.text("slopes are coordinate speeds, not local",x,y+204,13,secondary);
    ui.text("measurements of the speed of light.",x,y+224,13,secondary);
}
void App::laboratory(){
    float w=railWidth();
    Rect rail{W-w-25,95,w,696};
    if(pane!=Pane::Parameters&&pane!=Pane::Settings){
        panel(rail);
        float x=rail.x+15,y=rail.y+15,sw=(rail.w-39)/4;
        const char* names[]={"Photons","Orbits","Spacetime","Echoes"};
        for(int j=0;j<4;++j){
            Rect b{x+j*(sw+3),y,sw,38};
            bool on=int(lab.tab)==j;
            ui.box(b,10,on?Color(0x273d45):hover(b)?Color(0x252e3a):soft);
            ui.text(names[j],b.mid(),sw<80?12.f:13.f,on?aqua:white,Medium);
            hot(b,j==3?"Track images of an orbiting hot spot":"",[this,j]{
                lab.tab=Instrument(j);lab.expand=false;
                if(lab.tab==Instrument::Echoes&&sim.layer!=Layer::Visible)sim.layer=Layer::Thermal;
            });
        }
        Rect d{rail.x+18,y+55,w-36,rail.h-80};
        if(lab.tab==Instrument::Ray)rayPlot(d);
        else if(lab.tab==Instrument::Orbits)orbitPlot(d);
        else if(lab.tab==Instrument::Spacetime)spacetimePlot(d);
        else echoPlot(d);
    }
    ui.gradient({0,H-140,W,140},Color(0x03060b,0),Color(0x03060b,.96));
    float y=H-54;
    const char* titles[]={"Photon inspector","Circular orbits","Light cones","Light echoes"};
    ui.text(titles[int(lab.tab)],33,y-14,21,white,Medium);
    ui.text(lab.tab==Instrument::Ray?"Pick a point in the image to trace its ray.":
        lab.tab==Instrument::Echoes?"Drag the light curve to set the phase.":"Change the spin in Parameters.",
        33,y+14,13.3,secondary);
    transport(center(),y);
    tool({W-w-90,y-21,42,42},Icon::Layers,"Observation layers  ·  V",[this]{setPane(Pane::Layers);},pane==Pane::Layers||sim.layer!=Layer::Thermal);
    button({W-w-25,y-21,w*.48f,42},"Parameters",Icon::Adjust,[this]{setPane(Pane::Parameters);},pane==Pane::Parameters);
    button({W-w*.48f-25,y-21,w*.48f,42},"Reset view",Icon::Reset,[this]{resetView();});
}
}
