#include "render.hpp"
#include "geodesic.cuh"
#include <algorithm>
#include <iostream>
#include <png.h>

namespace umbra {
namespace {
void loadSky(GLuint& texId){
    glGenTextures(1,&texId);
    tex(0,texId);
    params(GL_TEXTURE_2D,GL_LINEAR_MIPMAP_LINEAR,GL_REPEAT);
    glTexParameteri(GL_TEXTURE_2D,GL_TEXTURE_WRAP_T,GL_CLAMP_TO_EDGE);
    // Latitude strips are stored in linear radiance, north first.
    constexpr int W=8192,H=1024;
    std::vector<std::uint32_t> strip(W*H);
    for(int attempt=0;attempt<2;++attempt){
        glTexImage2D(GL_TEXTURE_2D,0,attempt==0?GL_RGB9_E5:GL_RGBA16F,W,4*H,0,GL_RGB,
                     GL_UNSIGNED_INT_5_9_9_9_REV,nullptr);
        for(int i=0;i<4;++i){
            std::ifstream in(root/"assets"/"sky"/("gaia_"+std::to_string(i)+".rgb9e5"),std::ios::binary);
            if(!in.read(reinterpret_cast<char*>(strip.data()),W*H*4))
                throw std::runtime_error("Sky atlas missing or incomplete. Keep the assets folder with Umbra.");
            glTexSubImage2D(GL_TEXTURE_2D,0,0,i*H,W,H,GL_RGB,GL_UNSIGNED_INT_5_9_9_9_REV,strip.data());
        }
        glGenerateMipmap(GL_TEXTURE_2D);
        if(glGetError()==GL_NO_ERROR) return;
    }
    throw std::runtime_error("This GPU cannot sample the 8192 x 4096 sky atlas.");
}
// Wyman, Sloan and Shirley (JCGT 2013), piecewise Gaussian CIE matching
// functions. Integrate Planck radiance at 2 nm spacing and normalize Y.
V blackbody(double t){
    V xyz{};
    for(int nm=360;nm<=830;nm+=2){
        auto lobe=[&](double peak,double low,double high){
            return std::exp(-.5*sq((nm-peak)*(nm<peak?low:high)));
        };
        V cie{
            .362*lobe(442.,.0624,.0374)+1.056*lobe(599.8,.0264,.0323)-.065*lobe(501.1,.049,.0382),
            .821*lobe(568.8,.0213,.0247)+.286*lobe(530.9,.0613,.0322),
            1.217*lobe(437.,.0845,.0278)+.681*lobe(459.,.0385,.0725)
        };
        double radiance=std::pow(550./nm,5)/std::expm1(1.438776877e7/(nm*t));
        xyz=xyz+cie*radiance;
    }
    V rgb{3.2406*xyz.x-1.5372*xyz.y-.4986*xyz.z,
          -.9689*xyz.x+1.8758*xyz.y+.0415*xyz.z,
          .0557*xyz.x-.2040*xyz.y+1.0570*xyz.z};
    rgb={std::max(rgb.x,0.),std::max(rgb.y,0.),std::max(rgb.z,0.)};
    return rgb*(1./dot(rgb,{.2126,.7152,.0722}));
}
void initSpectrum(GLuint& id){
    std::array<float,3*1024> lut{};
    for(int i=0;i<1024;i++){
        auto c=blackbody(800+19200.*(i+.5)/1024.);
        lut[i*3]=float(c.x);lut[i*3+1]=float(c.y);lut[i*3+2]=float(c.z);
    }
    glGenTextures(1,&id);tex(0,id,GL_TEXTURE_1D);params(GL_TEXTURE_1D);
    glTexImage1D(GL_TEXTURE_1D,0,GL_RGB16F,1024,0,GL_RGB,GL_FLOAT,lut.data());
}
void samplers(const Program& p){
    p.use();p.i("skymap",0);p.i("flow",1);p.i("flux",2);p.i("planck",3);p.i("transfer",4);
}
}
GpuMeter::GpuMeter(){glGenQueries(count,q);}
GpuMeter::~GpuMeter(){glDeleteQueries(count,q);}
void GpuMeter::start(){
    poll();
    active=queued<count;
    if(active)glBeginQuery(GL_TIME_ELAPSED,q[head]);
}
void GpuMeter::finish(){
    if(!active)return;
    glEndQuery(GL_TIME_ELAPSED);
    head=(head+1)%count;queued++;active=false;
}
float GpuMeter::poll(bool sync){
    while(queued){
        int j=(head+count-queued)%count;
        GLint ok=0;
        glGetQueryObjectiv(q[j],GL_QUERY_RESULT_AVAILABLE,&ok);
        if(!ok&&!sync)break;
        GLuint64 ns=0;glGetQueryObjectui64v(q[j],GL_QUERY_RESULT,&ns);
        if(ns>0 && ns<10000000000ULL)last=float(ns*1.e-6);
        --queued;
    }
    return last;
}
Render::Render(bool allowCuda){
    glGenVertexArrays(1,&vao);glBindVertexArray(vao);
    glDisable(GL_DITHER);glDisable(GL_MULTISAMPLE);
    glDisable(GL_DEPTH_TEST);glDisable(GL_CULL_FACE);
    hw.name=reinterpret_cast<const char*>(glGetString(GL_RENDERER));
    hw.driver=reinterpret_cast<const char*>(glGetString(GL_VERSION));
    glGetIntegerv(GL_MAJOR_VERSION,&hw.major);glGetIntegerv(GL_MINOR_VERSION,&hw.minor);
#ifdef UMBRA_CUDA
    if(allowCuda){
        try{
            device=std::make_unique<Integrator>();
            cuda=true;hw=device->card;
            glGenTextures(1,&bufferTex);bufferShade.load("radiance.frag","screen.vert","#define CUDA_MAP 1");
            samplers(bufferShade);
        }catch(const std::exception& e){
            std::cerr<<"CUDA unavailable, using portable GPU tracing. "<<e.what()<<"\n";
            cuda=false;device.reset();
        }
    }
#else
    (void)allowCuda;
#endif
    std::cout<<"GPU  "<<hw.name<<"  /  "<<hw.driver<<"  /  "<<(cuda?"CUDA":"OpenGL")<<"\n";
    gas.load("flow.frag");down.load("down.frag");up.load("up.frag");
    develop.load("develop.frag");radiance.load("radiance.frag");
    develop.use();develop.i("source",0);develop.i("scatter",1);
    samplers(radiance);
    flow.size(2048,2048,GL_RG16F);
    flow.bind();gas.use();triangle();
    glBindFramebuffer(GL_FRAMEBUFFER,0);tex(0,flow.id);
    glGenerateMipmap(GL_TEXTURE_2D);params(GL_TEXTURE_2D,GL_LINEAR_MIPMAP_LINEAR,GL_REPEAT);
    ensureGL("Flow generation");
    loadSky(atlas);
    initSpectrum(planck);
    glGenTextures(1,&flux);tex(0,flux,GL_TEXTURE_1D);params(GL_TEXTURE_1D);
    glTexImage1D(GL_TEXTURE_1D,0,GL_R32F,disk::DiskTable::size,0,GL_RED,GL_FLOAT,nullptr);
    ensureGL("Radiance tables");
}
Render::~Render(){
    glDeleteTextures(1,&atlas);glDeleteTextures(1,&planck);glDeleteTextures(1,&flux);
    glDeleteTextures(1,&bufferTex);glDeleteVertexArrays(1,&vao);
}
void Render::sensors(){
#ifdef UMBRA_CUDA
    if(device){device->updateSensor();device->card.display=hw.display;hw=device->card;}
#endif
}
void Render::measure(bool sync){
    stats.traceMs=traceMeter.poll(sync);
#ifdef UMBRA_CUDA
    if(device)stats.traceMs=device->milliseconds(sync);
#endif
    stats.shadeMs=shadeMeter.poll(sync);
}
void Render::updateTable(const Scene& scene){
    if(tableSpin==scene.spin && table.outer==scene.outer)return;
    tableSpin=scene.spin;table=disk::make_table(scene.spin,scene.outer);
    tex(2,flux,GL_TEXTURE_1D);
    glTexSubImage1D(GL_TEXTURE_1D,0,0,table.size,GL_RED,GL_FLOAT,table.values.data());
}
Scan Render::prepare(const Scene& s,int w,int h,float scale,Quality quality,float dx,float dy) const{
    int W=std::max(1,int(std::lround(w*scale))),H=std::max(1,int(std::lround(h*scale)));
    float step=quality==Quality::Precision?.05f:quality==Quality::Native?.09f:.112f;
    return {s.view,s.spin,disk::isco(s.spin),s.disk?s.outer:0.,step,step<.07f?1024:512,W,H,float(w)/h,dx,dy};
}
void Render::traceGL(const Scan& s,Target& dst){
    if(!geodesic.id)geodesic.load("geodesic.frag");
    dst.size(s.width,s.height,GL_RGBA32F,GL_NEAREST);dst.bind();
    const auto& p=geodesic;p.use();
    auto f=s.view.axes();
    auto c=gr::camera(float(s.view.r),float(s.spin),float(s.view.theta),0.f,s.view.rain);
    p.f("uFront",f.forward.x,f.forward.y,f.forward.z);p.f("uRight",f.right.x,f.right.y,f.right.z);
    p.f("uUp",f.up.x,f.up.y,f.up.z);p.f("uResolution",s.width,s.height);
    p.f("uLens",s.aspect,f.tanHalf,s.shiftX,s.shiftY);
    p.f("uCamera",c.r,c.a,c.s,c.c);p.f("uBasis",c.sqrtSigma,c.bScale,c.omega,c.halfGap);
    p.f("uRates",c.E0,c.Eslope,c.u0,c.uSlope);p.f("uStart",c.startShift.phi,c.startShift.time,c.phi);
    p.f("uDisk",s.inner,s.outer,s.step);
    glUniform3i(p.loc("uFlags"),s.view.rain,s.view.stereo,s.limit);
    triangle();
}
const Target& Render::render(const Scene& scene,const Scan& s,int w,int h,bool telescope){
    auto& path=telescope?remote:primary;
    bool useCuda=cuda&&!telescope;
    glBindVertexArray(vao);glDisable(GL_BLEND);glDisable(GL_SCISSOR_TEST);
    int W=s.width,H=s.height;
    bool changed=!path.valid||!path.previous.same(s);
    if(!telescope){stats.w=W;stats.h=H;stats.traced=changed;}
    if(changed){
#ifdef UMBRA_CUDA
        if(useCuda){
            device->allocate(size_t(w)*h);
            device->trace(s);
            tex(4,bufferTex,GL_TEXTURE_BUFFER);
            glTexBuffer(GL_TEXTURE_BUFFER,GL_RGBA32F,device->buffer());
        }else
#endif
        {
            if(!telescope)traceMeter.start();
            traceGL(s,path.transfer);
            if(!telescope)traceMeter.finish();
        }
        path.previous=s;path.valid=true;
    }
    if(!telescope)shadeMeter.start();
    updateTable(scene);
    path.light.size(W,H);
    path.light.bind();
    auto& p=useCuda?bufferShade:radiance;
    p.use();tex(0,atlas);tex(1,flow.id);tex(2,flux,GL_TEXTURE_1D);tex(3,planck,GL_TEXTURE_1D);
    if(useCuda)tex(4,bufferTex,GL_TEXTURE_BUFFER);else tex(4,path.transfer.id);
    double temperature=disk::temperature(table.peak,scene.mass,scene.edd,scene.spin);
    p.i("width",W);p.i("layer",int(scene.layer));p.f("spin",scene.spin);p.f("inner",table.inner);
    p.f("outer",table.outer);p.f("invDx",table.inv_dx);p.f("peakQ",table.peak);p.f("peakT",temperature);
    p.f("tNow",scene.time);p.f("phiCamera",wrapped(scene.view.phi));p.f("turbulence",scene.turbulence);
    p.f("skyGain",scene.sky);p.f("diskGain",2.55*scene.edd/.07);
    // Auto-range the spectral instrument for the tremendous range of
    // mass scales. Mass-specific surface temperatures remain in kelvin.
    p.f("tempScale",4620.0/disk::temperature(table.peak,scene.mass,.07,scene.spin));
    triangle();
    float opt=scene.layer==Layer::Thermal?float(scene.optics)*.45f:0.f;
    float norm=0.f;
    constexpr float weight=1.115f;
    if(opt>0){
        int levels=clamp(int(std::log2(H))-3,3,8);
        int x=W,y=H;
        down.use();
        for(int i=0;i<levels;i++){
            x=std::max(1,x/2);y=std::max(1,y/2);
            auto& b=path.blur[i];
            b.size(x,y);b.bind();
            tex(0,i==0?path.light.id:path.blur[i-1].id);triangle();
            norm=1.f+weight*norm;
        }
        glEnable(GL_BLEND);glBlendFunc(GL_ONE,GL_ONE);up.use();up.f("weight",weight);
        for(int i=levels-2;i>=0;i--){
            path.blur[i].bind();tex(0,path.blur[i+1].id);triangle();
        }
        glDisable(GL_BLEND);
    }
    path.display.size(w,h,GL_RGBA8);path.display.bind();
    develop.use();tex(0,path.light.id);tex(1,path.blur[0].id);
    develop.f("optical",opt);develop.f("scatterNorm",norm>0?1.f/norm:0.f);
    develop.i("upscale",int(W!=w||H!=h));
    develop.f("exposure",scene.layer==Layer::Thermal?std::exp2(scene.exposure):1.f);
    triangle();
    if(!telescope){shadeMeter.finish();measure(false);}
    ensureGL("Rendering");
    return path.display;
}
void Render::present(){
    const auto& d=primary.display;
    glBindFramebuffer(GL_READ_FRAMEBUFFER,d.fb);
    glBindFramebuffer(GL_DRAW_FRAMEBUFFER,0);
    glBlitFramebuffer(0,0,d.w,d.h,0,0,d.w,d.h,GL_COLOR_BUFFER_BIT,GL_NEAREST);
}
std::vector<RayValue> Render::readback(const Scan& scan,bool gpu){
    glBindVertexArray(vao);glDisable(GL_BLEND);
    primary.valid=false;
    int n=scan.width*scan.height;
#ifdef UMBRA_CUDA
    if(gpu&&device){device->trace(scan);return device->read(n);}
#else
    (void)gpu;
#endif
    Target tmp;traceGL(scan,tmp);
    std::vector<RayValue> v(n);glReadPixels(0,0,scan.width,scan.height,GL_RGBA,GL_FLOAT,v.data());
    ensureGL("Reading transfer map");
    return v;
}
void savePNG(const fs::path& path,const Target& image){
    std::vector<unsigned char> bytes(size_t(image.w)*image.h*4);
    image.bind();
    glReadPixels(0,0,image.w,image.h,GL_RGBA,GL_UNSIGNED_BYTE,bytes.data());
    for(size_t i=3;i<bytes.size();i+=4)bytes[i]=255;
    if(!path.parent_path().empty())fs::create_directories(path.parent_path());
    png_image out{};out.version=PNG_IMAGE_VERSION;out.width=image.w;out.height=image.h;
    out.format=PNG_FORMAT_RGBA;
    png_alloc_size_t n=0;
    if(!png_image_write_to_memory(&out,nullptr,&n,0,bytes.data(),-4*image.w,nullptr))
        throw std::runtime_error(out.message);
    std::vector<unsigned char> file(n);
    if(!png_image_write_to_memory(&out,file.data(),&n,0,bytes.data(),-4*image.w,nullptr))
        throw std::runtime_error(out.message);
    png_image_free(&out);
    if(!std::ofstream(path,std::ios::binary).write(reinterpret_cast<const char*>(file.data()),std::streamsize(n)))
        throw std::runtime_error("Could not save the image.");
}
}
