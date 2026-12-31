#pragma once
#include "gl.hpp"
#include "engine.hpp"
#include <unordered_map>
#include <string_view>
#include <functional>
#include <array>
#include <utility>

namespace umbra {
using Str=std::string;
using SV=std::string_view;
struct Point {
    float x=0,y=0;
    Point operator+(Point b) const {return {x+b.x,y+b.y};}
    Point operator-(Point b) const {return {x-b.x,y-b.y};}
    Point operator*(float s) const {return {x*s,y*s};}
    float len() const{return std::sqrt(x*x+y*y);}
};
struct Rect {
    float x=0,y=0,w=0,h=0;
    float cx()const{return x+.5f*w;}
    float cy()const{return y+.5f*h;}
    float r()const{return x+w;}
    float b()const{return y+h;}
    Point mid()const{return {cx(),cy()};}
    bool has(Point p)const{return x<=p.x&&p.x<r()&&y<=p.y&&p.y<b();}
    Rect pad(float d)const{return {x+d,y+d,w-2*d,h-2*d};}
    Rect shift(float dx,float dy)const{return {x+dx,y+dy,w,h};}
};
struct Color {
    float r,g,b,a;
    constexpr Color(unsigned rgb=0xffffff,float alpha=1)
        :r(((rgb>>16)&255)/255.f),g(((rgb>>8)&255)/255.f),b((rgb&255)/255.f),a(alpha){}
    constexpr Color(float r,float g,float b,float a):r(r),g(g),b(b),a(a){}
    Color fade(float opacity) const{return {r,g,b,a*opacity};}
};
inline Color mixColor(Color a,Color b,float u){
    return {mix(a.r,b.r,u),mix(a.g,b.g,u),mix(a.b,b.b,u),mix(a.a,b.a,u)};
}
namespace palette {
constexpr Color white(0xf7f9fb),secondary(0xbcc5d1),muted(0x98a5b6),dim(0x788497),
    line(0xe1efff,.135f),soft(0xffffff,.07f),ink(0x080c11),surface(0x101419,.97f),
    aqua(0x8de6ec),mint(0x85e5c1),warm(0xffbb77),danger(0xff897a),gold(0xffce93);
}
enum Font { Regular,Medium,Bold,Mono };
enum Justify { Left,Center,Right };
enum class Icon {
    Orbit,Fall,Lab,Camera,Settings,Expand,Contract,Help,Down,Up,Left,Right,Close,
    Reset,Pause,Play,Minus,Plus,Target,Adjust,Grid,Layers,Clock,Back,Check,Eye,
    Aperture,Arrow,Speed,Full,Hide,Export,Home,Lock,Compass,Ruler,Chart,Focus,Sun,
    Chevron,Mountain,Light,Telescope,Pin,Swap,Info,Dot,Move,ArrowUp
};

struct Canvas {
    struct Vert {Point pos,uv;Color tint;std::array<float,4> data;float kind;};
    struct FontState;
    FontState* face;
    Program program;
    GLuint vao=0,vbo=0,texId=0;
    std::vector<Vert> points;
    float W=0,H=0,px=1;
    Canvas();
    ~Canvas();
    void begin(int w,int h,float unit);
    void draw(GLuint inset=0);
    float width(SV text,float size,Font f=Regular,float tracking=0);
    void text(SV text,float x,float y,float size,Color c=palette::white,Font f=Regular,
              Justify align=Left,float tracking=0);
    void text(SV s,Point p,float size,Color c=palette::white,Font f=Regular,
              Justify align=Center,float tracking=0){text(s,p.x,p.y,size,c,f,align,tracking);}
    void quad(Rect box,float radius,Color c,float stroke=0,int type=2);
    void box(Rect b,float r,Color c){quad(b,r,c);}
    void outline(Rect b,float r,Color c,float stroke=1){quad(b,r,c,stroke);}
    void image(Rect b,float r,float alpha=1){quad(b,r,Color(0xffffff,alpha),0,3);}
    void dot(Point p,float r,Color c){quad({p.x-r,p.y-r,r*2,r*2},r,c);}
    void ring(Point p,float r,Color c,float stroke=1){quad({p.x-r,p.y-r,r*2,r*2},r,c,stroke);}
    void gradient(Rect b,Color a,Color d,bool horizontal=false);
    void line(Point a,Point b,float thick,Color c);
    void line(float x,float y,float x1,float y1,float thick,Color c){line({x,y},{x1,y1},thick,c);}
    void path(std::initializer_list<Point> vertices,float thick,Color c,bool closed=false);
    void arc(Point p,float r,float from,float to,float thick,Color c,int n=32);
    void tri(Point a,Point b,Point c,Color tint);
    void icon(Icon glyph,Point p,float size,Color c,float stroke=1.65f);
    void logo(Point center,float size,Color c);
};
template<class... Args> inline Str fmt(const char* f,Args... args){
    char buf[512];std::snprintf(buf,sizeof buf,f,args...);return buf;
}
}
