#include "canvas.hpp"
#include <ft2build.h>
#include FT_FREETYPE_H
#include FT_MULTIPLE_MASTERS_H
#include <map>
#include <cstring>

namespace umbra {
namespace {
constexpr int atlasSize=2048;
uint32_t codepoint(SV s,size_t& i){
    unsigned char c=static_cast<unsigned char>(s[i++]);
    if(c<128)return c;
    uint32_t cp=c&((c<224)?31:(c<240?15:7));
    int n=c<224?1:(c<240?2:3);
    while(n-- && i<s.size())cp=(cp<<6)|(s[i++]&63);
    return cp;
}
}
struct Canvas::FontState {
    struct Glyph {int x{},y{},w{},h{},left{},top{};float advance=0;};
    std::unordered_map<uint64_t,Glyph> cache;
    FT_Library lib{};
    FT_Face fonts[4]{};
    int x=1,y=1,row=0;
    Str sans,mono;
    FontState():sans(readFile(root/"assets"/"fonts"/"Inter.ttf")),
                mono(readFile(root/"assets"/"fonts"/"SourceCodePro-Medium.otf")){
        if(FT_Init_FreeType(&lib))throw std::runtime_error("FreeType initialization failed.");
        for(int i=0;i<4;++i){
            auto& data=i==Mono?mono:sans;
            auto& face=fonts[i];
            if(FT_New_Memory_Face(lib,reinterpret_cast<const FT_Byte*>(data.data()),FT_Long(data.size()),0,&face))
                throw std::runtime_error("Cannot load the UI fonts.");
            if(i!=Mono){
                FT_MM_Var* mm=nullptr;
                if(!FT_Get_MM_Var(face,&mm)){
                    std::vector<FT_Fixed> axes(mm->num_axis);
                    for(unsigned j=0;j<mm->num_axis;j++){
                        auto& a=mm->axis[j];
                        axes[j]=a.tag==FT_MAKE_TAG('w','g','h','t')?(i==Regular?430:i==Medium?550:670)*65536:a.def;
                    }
                    FT_Set_Var_Design_Coordinates(face,mm->num_axis,axes.data());
                    FT_Done_MM_Var(lib,mm);
                }
            }
        }
    }
    ~FontState(){for(auto f:fonts)FT_Done_Face(f);FT_Done_FreeType(lib);}
    const Glyph& load(Font font,int size,uint32_t code,GLuint id){
        uint64_t key=(uint64_t(font)<<56)|(uint64_t(size)<<32)|code;
        auto it=cache.find(key);
        if(it!=cache.end())return it->second;
        auto f=fonts[font];auto index=FT_Get_Char_Index(f,code);
        if(!index){ f=fonts[Regular];index=FT_Get_Char_Index(f,code); }
        FT_Set_Pixel_Sizes(f,0,size);
        if(FT_Load_Glyph(f,index,FT_LOAD_RENDER|FT_LOAD_TARGET_LIGHT))
            throw std::runtime_error("A glyph failed to render.");
        auto g=f->glyph;
        int w=int(g->bitmap.width),h=int(g->bitmap.rows);
        if(x+w+2>=atlasSize){x=1;y+=row+2;row=0;}
        if(y+h+2>=atlasSize)throw std::runtime_error("Glyph atlas exhausted.");
        Glyph glyph{x,y,w,h,g->bitmap_left,g->bitmap_top,float(g->linearHoriAdvance/65536.)};
        if(h&&w){
            tex(0,id);glPixelStorei(GL_UNPACK_ALIGNMENT,1);
            glTexSubImage2D(GL_TEXTURE_2D,0,x,y,w,h,GL_RED,GL_UNSIGNED_BYTE,g->bitmap.buffer);
            glPixelStorei(GL_UNPACK_ALIGNMENT,4);
        }
        x+=w+2;row=std::max(row,h);
        return cache.emplace(key,glyph).first->second;
    }
};
Canvas::Canvas():face(new FontState){
    glGenTextures(1,&texId);tex(0,texId);params(GL_TEXTURE_2D);
    std::vector<unsigned char> blank(atlasSize*atlasSize,0);
    glTexImage2D(GL_TEXTURE_2D,0,GL_R8,atlasSize,atlasSize,0,GL_RED,GL_UNSIGNED_BYTE,blank.data());
    program.load("overlay.frag","overlay.vert");
    program.use();program.i("fontTex",0);program.i("inset",1);
    glGenVertexArrays(1,&vao);glBindVertexArray(vao);glGenBuffers(1,&vbo);glBindBuffer(GL_ARRAY_BUFFER,vbo);
    const int sizes[]={2,2,4,4,1};
    size_t offset=0;
    for(int i=0;i<5;i++){
        glEnableVertexAttribArray(i);
        glVertexAttribPointer(i,sizes[i],GL_FLOAT,GL_FALSE,sizeof(Vert),reinterpret_cast<const void*>(offset));
        offset+=sizeof(float)*sizes[i];
    }
    points.reserve(32000);
    ensureGL("Overlay resources");
}
Canvas::~Canvas(){
    glDeleteBuffers(1,&vbo);glDeleteVertexArrays(1,&vao);glDeleteTextures(1,&texId);delete face;
}
void Canvas::begin(int w,int h,float unit){
    points.clear();
    px=unit;W=w/unit;H=h/unit;
    if(face->y>atlasSize*2/3){
        face->cache.clear();face->x=face->y=1;face->row=0;
        std::vector<unsigned char> blank(atlasSize*atlasSize,0);
        tex(0,texId);glTexSubImage2D(GL_TEXTURE_2D,0,0,0,atlasSize,atlasSize,GL_RED,GL_UNSIGNED_BYTE,blank.data());
    }
}
void Canvas::draw(GLuint inset){
    if(points.empty())return;
    program.use();program.f("size",W,H);program.f("px",px);glBindVertexArray(vao);
    glBindBuffer(GL_ARRAY_BUFFER,vbo);
    glBufferData(GL_ARRAY_BUFFER,GLsizeiptr(points.size()*sizeof(Vert)),points.data(),GL_STREAM_DRAW);
    tex(0,texId);tex(1,inset);
    glEnable(GL_BLEND);glBlendFunc(GL_SRC_ALPHA,GL_ONE_MINUS_SRC_ALPHA);
    glDrawArrays(GL_TRIANGLES,0,GLsizei(points.size()));glDisable(GL_BLEND);
}
float Canvas::width(SV s,float size,Font f,float tracking){
    float w=0;int sz=std::max(7,int(std::round(size*px)));
    for(size_t i=0;i<s.size();){
        auto code=codepoint(s,i);
        if(code==0x2299||code==0x2609){w+=size*.78f+tracking;continue;}
        auto& g=face->load(f,sz,code,texId);w+=g.advance/px+tracking;
    }
    return s.empty()?0:w-tracking;
}
void Canvas::text(SV s,float x,float y,float size,Color c,Font f,Justify align,float tracking){
    if(c.a<=0||s.empty())return;
    if(align!=Left)x-=width(s,size,f,tracking)*(align==Center?.5f:1.f);
    int sz=std::max(7,int(std::round(size*px)));
    y=std::round(y*px+.345f*sz);
    x*=px;
    for(size_t i=0;i<s.size();){
        auto code=codepoint(s,i);
        if(code==0x2299||code==0x2609){
            Point p{x/px+size*.389f,y/px-size*.206f};
            ring(p,size*.28f,c,size*.069f);dot(p,size*.084f,c);
            x+=(size*.78f+tracking)*px;continue;
        }
        auto& g=face->load(f,sz,code,texId);
        if(g.w&&g.h){
            float left=std::round(x)+g.left,top=y-g.top;
            auto v=[&](int u,int t){return Vert{{(left+u)/px,(top+t)/px},
                {float(g.x+u)/atlasSize,float(g.y+t)/atlasSize},c,{},1};};
            Vert a=v(0,0),b=v(g.w,0),d=v(0,g.h),e=v(g.w,g.h);
            points.insert(points.end(),{a,b,e,e,d,a});
        }
        x+=g.advance+tracking*px;
    }
}
void Canvas::quad(Rect b,float r,Color c,float stroke,int type){
    if(b.w<=0||b.h<=0||c.a<=0)return;
    float w=b.w*.5f,h=b.h*.5f;
    r=std::min(std::min(w,h),r);
    float edge=.85f/px+stroke*.5f;
    auto v=[&](float x,float y){
        Point d{x*(w+edge),y*(h+edge)};
        return Vert{b.mid()+d,d,c,{w,h,r,stroke},float(type)};
    };
    Vert a=v(-1,-1),p=v(1,-1),q=v(1,1),d=v(-1,1);
    points.insert(points.end(),{a,p,q,q,d,a});
}
void Canvas::gradient(Rect b,Color start,Color end,bool horizontal){
    Vert a{{b.x,b.y},{},start,{},0},p{{b.r(),b.y},{},horizontal?end:start,{},0};
    Vert d{{b.x,b.b()},{},horizontal?start:end,{},0},q{{b.r(),b.b()},{},end,{},0};
    points.insert(points.end(),{a,p,q,q,d,a});
}
void Canvas::line(Point a,Point b,float thick,Color c){
    Point dir=b-a;
    float l=dir.len();
    if(l<=.0001f||c.a<=0)return;
    dir=dir*(1.f/l);
    Point normal{-dir.y,dir.x},center=(a+b)*.5f;
    float r=.5f*thick,k=.5f*l+r,margin=.75f/px;
    auto v=[&](float x,float y){
        Point d{x*(k+margin),y*(r+margin)};
        return Vert{center+dir*d.x+normal*d.y,d,c,{k,r,r,0},2};
    };
    Vert x=v(-1,-1),y=v(1,-1),z=v(1,1),w=v(-1,1);
    points.insert(points.end(),{x,y,z,z,w,x});
}
void Canvas::path(std::initializer_list<Point> v,float t,Color c,bool closed){
    auto prev=v.begin();
    for(auto i=prev+1;i!=v.end();++i){line(*prev,*i,t,c);prev=i;}
    if(closed)line(*prev,*v.begin(),t,c);
}
void Canvas::arc(Point p,float r,float from,float to,float t,Color c,int n){
    Point prev{};
    for(int i=0;i<=n;i++){
        float a=from+(to-from)*i/n;
        Point at=p+Point{std::cos(a),std::sin(a)}*r;
        if(i)line(prev,at,t,c);
        prev=at;
    }
}
void Canvas::tri(Point a,Point b,Point c,Color tint){
    points.insert(points.end(),{{a,{},tint,{},0},{b,{},tint,{},0},{c,{},tint,{},0}});
}
void Canvas::logo(Point p,float size,Color tint){
    float u=size/44.f;
    auto ell=[&](float rx,float ry,float a,float b,float t){
        Point prev{};
        for(int i=0;i<=58;i++){
            float ang=a+(b-a)*i/58;
            float x=rx*std::cos(ang),y=ry*std::sin(ang);
            auto at=p+Point{.928f*x+.372f*y,-.372f*x+.928f*y}*u;
            if(i)line(prev,at,u*t,tint);
            prev=at;
        }
    };
    ell(14.5,14.5,3.35,6.08,2.6);ell(14.5,14.5,.69,2.45,2.6);
    ell(22.3,5.1,-.86,4.02,1.85);
    ell(17.5,2.4,-.57,3.71,1.25);
}
void Canvas::icon(Icon g,Point p,float size,Color c,float stroke){
    float u=size/24,t=u*stroke;
    auto pt=[&](float x,float y){return p+Point{x-12,y-12}*u;};
    auto l=[&](float x,float y,float a,float b){line(pt(x,y),pt(a,b),t,c);};
    auto path=[&](std::initializer_list<Point> v){
        auto prev=v.begin();
        for(auto i=prev+1;i!=v.end();++i){l(prev->x,prev->y,i->x,i->y);prev=i;}
    };
    auto circ=[&](float x,float y,float r){ring(pt(x,y),r*u,c,t);};
    auto spot=[&](float x,float y,float r){dot(pt(x,y),r*u,c);};
    auto square=[&](float x,float y,float w,float h,float r){auto a=pt(x,y);outline({a.x,a.y,w*u,h*u},r*u,c,t);};
    switch(g){
    case Icon::Orbit:case Icon::Compass:{
        circ(12,12,7.6);
        Point prev{};
        for(int i=0;i<=32;++i){
            float a=i*6.283185f/32;float x=11.4f*std::cos(a),y=3.7f*std::sin(a);
            Point v=p+Point{.87f*x+.5f*y,.87f*y-.5f*x}*u;
            if(i&&(a<.89||a>2.26))line(prev,v,t*.91f,c);
            prev=v;
        } break;
    }
    case Icon::Fall:path({{12,2},{12,15},{7,10}});l(12,15,17,10);path({{4,14},{12,21},{20,14}});break;
    case Icon::Lab:path({{8,3},{16,3}});path({{9,3},{9,10},{3.5,19},{4.5,21},{19.5,21},{20.5,19},{15,10},{15,3}});path({{6.7,14},{10,14},{13,15},{17.8,15}});break;
    case Icon::Camera:path({{4,6.5},{7.5,6.5},{9,4},{15,4},{16.5,6.5},{20,6.5},{22,8.5},{22,18},{20,20},{4,20},{2,18},{2,8.5},{4,6.5}});circ(12,13,4);break;
    case Icon::Settings:{
        circ(12,12,3.4);Point prev{};
        for(int i=0;i<=32;i++){
            float a=i*6.283185f/32, r=(i%4==0||i%4==1)?10.0f:8.3f;
            Point q=p+Point{std::cos(a),std::sin(a)}*(r*u);
            if(i)line(prev,q,t,c);
            prev=q;
        }break;
    }
    case Icon::Expand:case Icon::Contract:case Icon::Full:case Icon::Focus:
        for(int i:{-1,1})for(int j:{-1,1}){
            float a=g==Icon::Contract?4:9,b=13-a;
            l(12+a*i,12+a*j,12+b*i,12+a*j);l(12+a*i,12+a*j,12+a*i,12+b*j);}
        if(g==Icon::Focus)circ(12,12,3.6);
        break;
    case Icon::Help:circ(12,12,9.4);arc(pt(12,9.5),2.6*u,3.25,7.05,t,c,12);path({{13.9,11.3},{12,13},{12,14}});spot(12,17,1.05);break;
    case Icon::Info:circ(12,12,9.4);l(12,11,12,16.4);spot(12,7.3,1.12);break;
    case Icon::Up:path({{6,15},{12,9},{18,15}});break;
    case Icon::Down:path({{6,9},{12,15},{18,9}});break;
    case Icon::Right:case Icon::Chevron:path({{9,6},{15,12},{9,18}});break;
    case Icon::Left:path({{15,6},{9,12},{15,18}});break;
    case Icon::Close:l(6,6,18,18);l(18,6,6,18);break;
    case Icon::Reset:arc(p,8.2f*u,-2.42,2.78,t,c,30);path({{5.2,3},{5.2,8.4},{11,8.4}});break;
    case Icon::Play:tri(pt(6.2,3.3),pt(20.1,12),pt(6.2,20.7),c);break;
    case Icon::Pause:for(float x:{6.f,14.2f}){auto a=pt(x,4.6);box({a.x,a.y,3.8f*u,14.8f*u},.96f*u,c);}break;
    case Icon::Plus:l(12,5,12,19);[[fallthrough]];
    case Icon::Minus:l(5,12,19,12);break;
    case Icon::Target:circ(12,12,7.9);l(12,2,12,6);l(12,18,12,22);l(2,12,6,12);l(18,12,22,12);spot(12,12,1.15);break;
    case Icon::Adjust:for(int i=0;i<3;i++){
        float y=5.5f+6.5f*i,x=i==0?8:i==1?16:10;
        l(3,y,x-2.3f,y);l(x+2.3f,y,21,y);circ(x,y,2.15f);
    }break;
    case Icon::Grid:square(3,3,18,18,2);for(float x:{9.f,15.f}){l(x,3,x,21);l(3,x,21,x);}break;
    case Icon::Layers:path({{2,8},{12,3},{22,8},{12,13},{2,8}});path({{2,12},{12,17},{22,12}});path({{2,16},{12,21},{22,16}});break;
    case Icon::Clock:circ(12,12,9);path({{12,6},{12,12},{16,14.5}});break;
    case Icon::Back:l(4,12,20,12);path({{10,6},{4,12},{10,18}});break;
    case Icon::Check:path({{4,12},{9,17},{20,6}});break;
    case Icon::Eye:case Icon::Hide:arc(pt(12,16.7),11.7*u,3.61,5.81,t,c,20);arc(pt(12,7.3),11.7*u,.47,2.67,t,c,20);circ(12,12,3.5);if(g==Icon::Hide)l(3,3,21,21);break;
    case Icon::Aperture:circ(12,12,9.7);for(int i=0;i<6;++i){
        float a=i*1.04719755f;
        line(p+Point{std::cos(a),std::sin(a)}*(u*9.7f),p+Point{std::cos(a+1.85f),std::sin(a+1.85f)}*(u*4.5f),t,c);
    }break;
    case Icon::Arrow:l(4,12,20,12);path({{14,6},{20,12},{14,18}});break;
    case Icon::Speed:arc(pt(12,14),9*u,2.7,6.72,t,c,26);l(12,14,17,9);spot(12,14,1.6);break;
    case Icon::Export:l(12,3,12,14);path({{7.2,10},{12,15},{16.8,10}});path({{3,15},{3,19},{4,20},{20,20},{21,19},{21,15}});break;
    case Icon::Home:path({{2,11},{12,3},{22,11}});path({{5,9},{5,21},{19,21},{19,9}});break;
    case Icon::Lock:square(5,10,14,11,2);arc(pt(12,8),4*u,3.1416,6.283,t,c,14);l(8,8,8,10);l(16,8,16,10);break;
    case Icon::Ruler:square(3,7,18,10,2);for(int i=0;i<4;i++)l(6+i*4,7,6+i*4,i%2==0?12:10);break;
    case Icon::Chart:path({{3,18},{3,5}});path({{3,18},{21,18}});path({{5,13},{10,8},{13,11},{19,5}});break;
    case Icon::Sun:circ(12,12,4.6);for(int i=0;i<8;++i){float a=i*.785398f;Point q{std::cos(a),std::sin(a)};line(p+q*(7.5f*u),p+q*(10*u),t,c);}break;
    case Icon::Mountain:path({{2,19},{9,6},{16,19},{2,19}});path({{12,11},{16,5},{22,19},{16,19}});break;
    case Icon::Light:path({{13,2},{4,14},{11,14},{10,22},{20,9},{13,9},{13,2}});break;
    case Icon::Telescope:path({{3,10},{17,3},{20,10},{6,14},{3,10}});l(13,13,8,21);l(13,13,17,21);l(16,4,19,10);break;
    case Icon::Pin:circ(12,9,5.5);path({{7,12},{12,21},{17,12}});spot(12,9,1);break;
    case Icon::Swap:path({{3,8},{20,8},{16,4}});path({{21,16},{4,16},{8,20}});break;
    case Icon::Dot:spot(12,12,3.8);break;
    case Icon::Move:l(3,12,21,12);l(12,3,12,21);path({{7,8},{3,12},{7,16}});path({{17,8},{21,12},{17,16}});break;
    case Icon::ArrowUp:l(12,4,12,20);path({{6,10},{12,4},{18,10}});break;
    }
}
}
