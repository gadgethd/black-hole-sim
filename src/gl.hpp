#pragma once
#include <SDL3/SDL.h>
#include <SDL3/SDL_opengl.h>
#ifdef _WIN32
#undef near
#undef far
#endif
#include <stdexcept>
#include <string>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <cstdio>

namespace umbra {
namespace fs = std::filesystem;
// Windows exports OpenGL 1.1 directly. Load post-1.1 entry points from
// the actual current desktop context via SDL on every OS.
#define GL_FUNCTIONS(X) \
 X(glTexImage3D,PFNGLTEXIMAGE3DPROC) X(glFramebufferTextureLayer,PFNGLFRAMEBUFFERTEXTURELAYERPROC) \
 X(glActiveTexture,decltype(&::glActiveTexture)) \
 X(glGenBuffers,PFNGLGENBUFFERSPROC) X(glBufferData,PFNGLBUFFERDATAPROC) \
 X(glDeleteBuffers,PFNGLDELETEBUFFERSPROC) X(glBindBuffer,PFNGLBINDBUFFERPROC) \
 X(glGenVertexArrays,PFNGLGENVERTEXARRAYSPROC) X(glBindVertexArray,PFNGLBINDVERTEXARRAYPROC) \
 X(glDeleteVertexArrays,PFNGLDELETEVERTEXARRAYSPROC) X(glVertexAttribPointer,PFNGLVERTEXATTRIBPOINTERPROC) \
 X(glEnableVertexAttribArray,PFNGLENABLEVERTEXATTRIBARRAYPROC) \
 X(glGenFramebuffers,PFNGLGENFRAMEBUFFERSPROC) X(glBindFramebuffer,PFNGLBINDFRAMEBUFFERPROC) \
 X(glFramebufferTexture2D,PFNGLFRAMEBUFFERTEXTURE2DPROC) X(glDeleteFramebuffers,PFNGLDELETEFRAMEBUFFERSPROC) \
 X(glBlitFramebuffer,PFNGLBLITFRAMEBUFFERPROC) X(glCheckFramebufferStatus,PFNGLCHECKFRAMEBUFFERSTATUSPROC) \
 X(glCreateProgram,PFNGLCREATEPROGRAMPROC) X(glCreateShader,PFNGLCREATESHADERPROC) \
 X(glShaderSource,PFNGLSHADERSOURCEPROC) X(glCompileShader,PFNGLCOMPILESHADERPROC) \
 X(glGetShaderiv,PFNGLGETSHADERIVPROC) X(glGetShaderInfoLog,PFNGLGETSHADERINFOLOGPROC) \
 X(glAttachShader,PFNGLATTACHSHADERPROC) X(glLinkProgram,PFNGLLINKPROGRAMPROC) \
 X(glGetProgramiv,PFNGLGETPROGRAMIVPROC) X(glGetProgramInfoLog,PFNGLGETPROGRAMINFOLOGPROC) \
 X(glDeleteShader,PFNGLDELETESHADERPROC) X(glDeleteProgram,PFNGLDELETEPROGRAMPROC) \
 X(glUseProgram,PFNGLUSEPROGRAMPROC) X(glGetUniformLocation,PFNGLGETUNIFORMLOCATIONPROC) \
 X(glUniform1i,PFNGLUNIFORM1IPROC) X(glUniform1f,PFNGLUNIFORM1FPROC) \
 X(glUniform2f,PFNGLUNIFORM2FPROC) X(glUniform3f,PFNGLUNIFORM3FPROC) \
 X(glUniform3i,PFNGLUNIFORM3IPROC) X(glUniform4f,PFNGLUNIFORM4FPROC) X(glUniform2i,PFNGLUNIFORM2IPROC) \
 X(glGenerateMipmap,PFNGLGENERATEMIPMAPPROC) X(glTexBuffer,PFNGLTEXBUFFERPROC) \
 X(glGenQueries,PFNGLGENQUERIESPROC) X(glDeleteQueries,PFNGLDELETEQUERIESPROC) \
 X(glGetQueryObjectiv,PFNGLGETQUERYOBJECTIVPROC) X(glGetQueryObjectui64v,PFNGLGETQUERYOBJECTUI64VPROC) \
 X(glBeginQuery,PFNGLBEGINQUERYPROC) X(glEndQuery,PFNGLENDQUERYPROC)
#define PROC(name,type) inline type name=nullptr;
GL_FUNCTIONS(PROC)
#undef PROC
inline void loadGL(){
#define PROC(name,type) name=reinterpret_cast<type>(SDL_GL_GetProcAddress(#name)); if(!name)throw std::runtime_error("Missing " #name " in the OpenGL driver.");
    GL_FUNCTIONS(PROC)
#undef PROC
}
#undef GL_FUNCTIONS

inline fs::path root;
inline std::string readFile(const fs::path& path){
    std::ifstream in(path, std::ios::binary);
    if(!in)throw std::runtime_error("Cannot open "+path.filename().u8string());
    std::ostringstream out;out<<in.rdbuf();return out.str();
}
inline void ensureGL(const char* when){
    auto e=glGetError();
    if(e!=GL_NO_ERROR)throw std::runtime_error(std::string(when)+" (OpenGL error "+std::to_string(e)+")");
}
inline void tex(int slot,GLuint id,GLenum target=GL_TEXTURE_2D){
    glActiveTexture(GL_TEXTURE0+slot);glBindTexture(target,id);
}
inline void params(GLenum target,GLint minfilter=GL_LINEAR,GLint wrap=GL_CLAMP_TO_EDGE){
    glTexParameteri(target,GL_TEXTURE_MIN_FILTER,minfilter);
    glTexParameteri(target,GL_TEXTURE_MAG_FILTER,minfilter==GL_NEAREST?GL_NEAREST:GL_LINEAR);
    glTexParameteri(target,GL_TEXTURE_WRAP_S,wrap);
    if(target!=GL_TEXTURE_1D)glTexParameteri(target,GL_TEXTURE_WRAP_T,wrap);
}
struct Program {
    GLuint id=0;
    Program()=default;
    Program(const Program&)=delete;
    ~Program(){if(id)glDeleteProgram(id);}
    void load(const std::string& frag,const std::string& vert="screen.vert",const std::string& defines=""){
        if(id)glDeleteProgram(id);
        id=glCreateProgram();
        for(int i=0;i<2;++i){
            const auto name=i?frag:vert;
            auto src=readFile(root/"shaders"/name);
            if(!defines.empty())src.insert(src.find('\n')+1,defines+"\n");
            // GLSL 4.10 lacks a native include directive. Expand only the
            // shared shader modules shipped alongside this executable.
            for(const char* module:{"color.glsl","geodesic.frag","quadrature.glsl","strata.glsl","corona.glsl","thermal.glsl","material.glsl","sky.glsl"}){
                std::string token=std::string("#include \"")+module+"\"";
                auto at=src.find(token);
                while(at!=std::string::npos){
                    auto part=readFile(root/"shaders"/module);
                    if(part.rfind("#version",0)==0)part.erase(0,part.find('\n')+1);
                    src.replace(at,token.size(),part);
                    at=src.find(token,at+part.size());
                }
            }
            GLuint shader=glCreateShader(i?GL_FRAGMENT_SHADER:GL_VERTEX_SHADER);
            const char* code=src.c_str();
            glShaderSource(shader,1,&code,nullptr);glCompileShader(shader);
            GLint ok=0;glGetShaderiv(shader,GL_COMPILE_STATUS,&ok);
            if(!ok){
                char log[8192]={};glGetShaderInfoLog(shader,sizeof log,nullptr,log);
                throw std::runtime_error(name+"\n"+log);
            }
            glAttachShader(id,shader);glDeleteShader(shader);
        }
        glLinkProgram(id);
        GLint ok=0;glGetProgramiv(id,GL_LINK_STATUS,&ok);
        if(!ok){
            char log[8192]={};glGetProgramInfoLog(id,sizeof log,nullptr,log);
            throw std::runtime_error(frag+" link error\n"+log);
        }
    }
    void use()const{glUseProgram(id);}
    GLint loc(const char* n)const{return glGetUniformLocation(id,n);}
    void i(const char* n,int x)const{glUniform1i(loc(n),x);}
    void f(const char* n,float x)const{glUniform1f(loc(n),x);}
    void f(const char* n,float x,float y)const{glUniform2f(loc(n),x,y);}
    void f(const char* n,float x,float y,float z)const{glUniform3f(loc(n),x,y,z);}
    void f(const char* n,float x,float y,float z,float w)const{glUniform4f(loc(n),x,y,z,w);}
};
struct Target {
    GLuint id=0,fb=0;
    int w=0,h=0;
    Target()=default;
    Target(const Target&)=delete;
    ~Target(){clear();}
    void clear(){
        if(id)glDeleteTextures(1,&id);
        if(fb)glDeleteFramebuffers(1,&fb);
        id=fb=w=h=0;
    }
    void size(int width,int height,int fmt=GL_RGBA16F,GLint filter=GL_LINEAR){
        if(!reserve(width,height,fmt,filter))throw std::runtime_error("Insufficient GPU memory for framebuffer.");
    }
    bool reserve(int width,int height,int fmt,GLint filter){
        if(w==width && h==height && id)return true;
        clear();
        w=width;h=height;
        glGenTextures(1,&id);tex(0,id);
        params(GL_TEXTURE_2D,filter);
        glTexImage2D(GL_TEXTURE_2D,0,fmt,w,h,0,GL_RGBA,GL_FLOAT,nullptr);
        GLenum error=glGetError();
        if(error==GL_OUT_OF_MEMORY){clear();return false;}
        if(error!=GL_NO_ERROR)throw std::runtime_error("OpenGL texture allocation failed ("+std::to_string(error)+").");
        glGenFramebuffers(1,&fb);glBindFramebuffer(GL_FRAMEBUFFER,fb);
        glFramebufferTexture2D(GL_FRAMEBUFFER,GL_COLOR_ATTACHMENT0,GL_TEXTURE_2D,id,0);
        if(glCheckFramebufferStatus(GL_FRAMEBUFFER)!=GL_FRAMEBUFFER_COMPLETE)
            throw std::runtime_error("Unsupported framebuffer format.");
        return true;
    }
    void bind() const {glBindFramebuffer(GL_FRAMEBUFFER,fb);glViewport(0,0,w,h);}
};
inline void triangle(){glDrawArrays(GL_TRIANGLES,0,3);}
}
