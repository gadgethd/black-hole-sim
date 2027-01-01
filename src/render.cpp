#include "render.hpp"
#include "strata.hpp"
#include "sky.hpp"
#include "geodesic.cuh"
#include "photometry.hpp"
#include "orbit.hpp"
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
void initSpectrum(GLuint& id){
    std::array<float,3*1024> lut{};
    for(int i=0;i<1024;i++){
        auto c=photometry::chromaticity(800+19200.*(i+.5)/1024.);
        lut[i*3]=float(c[0]);lut[i*3+1]=float(c[1]);lut[i*3+2]=float(c[2]);
    }
    glGenTextures(1,&id);tex(0,id,GL_TEXTURE_1D);params(GL_TEXTURE_1D);
    glTexImage1D(GL_TEXTURE_1D,0,GL_RGB16F,1024,0,GL_RGB,GL_FLOAT,lut.data());
}
void samplers(const Program& p){
    p.use();p.i("skymap",0);p.i("starMap",9);p.i("flow",1);p.i("flux",2);p.i("planck",3);p.i("transfer",4);p.i("visibleLut",5);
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
    glGetIntegerv(GL_MAX_TEXTURE_SIZE,&maxSize);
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
    if(cuda){
        // Allocate shader programs before the first pan or pause.
        surface.load("radiance.frag","screen.vert","#define CUDA_MAP 1\n#define UMBRA_SURFACE 1");
        samplers(surface);surface.i("fine",10);
        refineBuffer.load("radiance.frag","screen.vert","#define UMBRA_REFINE 1\n#define CUDA_MAP 1");
        samplers(refineBuffer);
        geodesic.load("geodesic.frag");
    }
    {
        constexpr int cols=4096,rows=2048;
        Target raw,partial,mean;
        raw.size(cols,rows);raw.bind();gas.use();triangle();
        Program reduce,normalize;
        reduce.load("annulus.frag");reduce.use();reduce.i("source",0);
        partial.size(cols/64,rows,GL_RGBA32F);partial.bind();tex(0,raw.id);triangle();
        mean.size(1,rows,GL_RGBA32F);mean.bind();tex(0,partial.id);triangle();
        normalize.load("normalize.frag");normalize.use();
        normalize.i("source",0);normalize.i("meanFlux",1);
        flow.size(cols,rows);flow.bind();tex(0,raw.id);tex(1,mean.id);triangle();
    }
    glBindFramebuffer(GL_FRAMEBUFFER,0);tex(0,flow.id);
    glGenerateMipmap(GL_TEXTURE_2D);params(GL_TEXTURE_2D,GL_LINEAR_MIPMAP_LINEAR,GL_REPEAT);
    ensureGL("Flow generation");
    loadSky(atlas);
    loadStars(stars);
    // Software rasterizers can advertise anisotropy yet introduce
    // discontinuous dark streaks for highly eccentric disk footprints.
    // Keep their trilinear filtering. Native GPUs get up to eight taps.
    const bool software=hw.name.find("llvmpipe")!=std::string::npos||
        hw.name.find("softpipe")!=std::string::npos||hw.name.find("Software Renderer")!=std::string::npos;
    if(!software&&(SDL_GL_ExtensionSupported("GL_EXT_texture_filter_anisotropic")||
                   SDL_GL_ExtensionSupported("GL_ARB_texture_filter_anisotropic"))){
        GLfloat supported=1;
        glGetFloatv(GL_MAX_TEXTURE_MAX_ANISOTROPY_EXT,&supported);
        for(GLuint id:{flow.id,atlas}){
            tex(0,id);
            glTexParameterf(GL_TEXTURE_2D,GL_TEXTURE_MAX_ANISOTROPY_EXT,std::min(8.f,supported));
        }
    }
    initSpectrum(planck);
    glGenTextures(1,&visible);tex(5,visible,GL_TEXTURE_1D);params(GL_TEXTURE_1D);
    glTexImage1D(GL_TEXTURE_1D,0,GL_RGB32F,photometry::size,0,GL_RGB,GL_FLOAT,photometry::table().data());
    glGenTextures(1,&flux);tex(0,flux,GL_TEXTURE_1D);params(GL_TEXTURE_1D);
    glTexImage1D(GL_TEXTURE_1D,0,GL_R32F,disk::DiskTable::size,0,GL_RED,GL_FLOAT,nullptr);
    ensureGL("Radiance tables");
}
Render::~Render(){
    glDeleteTextures(1,&eddies);glDeleteTextures(1,&visible);
    glDeleteTextures(1,&stars);glDeleteTextures(1,&atlas);glDeleteTextures(1,&planck);glDeleteTextures(1,&flux);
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
    const bool fine=quality==Quality::Precision||quality==Quality::Settled;
    if(quality==Quality::Precision&&std::max(W,H)<=maxSize/2&&size_t(W)*H<=9437184){
        W*=2;H*=2;
    }
    float step=fine?.05f:quality==Quality::Native?.09f:.112f;
    if(s.view.rain&&!fine){
        // The narrow photon region of a rapidly rotating hole is most
        // demanding late in a plunge. Tighten the step continuously as
        // the camera approaches it, leaving distant views unchanged.
        double spin=clamp((std::abs(s.spin)-.90)/.09,0.,1.);
        double nearHole=clamp(3.-s.view.r,0.,1.);
        step=std::min(step,float(.112-.046*spin*nearHole));
    }
    int refineCount=fine?(cuda?4:quality==Quality::Precision?2:1):
        (quality==Quality::Adaptive&&scale>(cuda?.92f:.99f)?1:0);
    // A shallow outer-lip crossing is sensitive to the angular step.
    if(s.hasDisc()&&s.heightScale>0.&&!s.hasGas())step=std::min(step,.098f);
    const double rin=disk::isco(s.spin);
    Scan scan{s.view,s.spin,rin,s.hasDisc()?s.outer:0.,step,step<.07f?1024:512,W,H,float(w)/h,dx,dy,refineCount};
    // Preserve full transport precision if texture or memory limits
    // prevent 2x primary supersampling, e.g. on a 5K monitor.
    scan.complete=quality==Quality::Precision;
    // Radiation-pressure scale height with a finite outer taper. Limit
    // H/r <= 1/9, where the circular thin-disc approximation is plausible.
    if(s.hasDisc()&&s.heightScale>0.&&!s.hasGas())
        scan.photosphere=float(std::min(.75*rin,1.5*s.edd*s.heightScale/disk::efficiency(s.spin)));
    return scan;
}
static void setCamera(const Program& p,const Scan& s){
    auto f=s.view.axes();
    auto c=gr::gpuCamera(s.view.r,s.spin,s.view.theta,s.view.rain);
    p.f("uFront",f.forward.x,f.forward.y,f.forward.z);p.f("uRight",f.right.x,f.right.y,f.right.z);
    p.f("uUp",f.up.x,f.up.y,f.up.z);p.f("uResolution",s.width,s.height);
    p.f("uLens",s.aspect,f.tanHalf,s.shiftX,s.shiftY);
    p.f("uCamera",c.r,c.a,c.s,c.c);p.f("uBasis",c.sqrtSigma,c.bScale,c.omega,c.halfGap);
    p.f("uRates",c.E0,c.Eslope,c.u0,c.uSlope);p.f("uStart",c.startShift.phi,c.startShift.time,c.phi);
    p.f("uDisk",s.inner,s.outer,s.step);p.f("uHeight",s.photosphere);
    glUniform3i(p.loc("uFlags"),s.view.rain,s.view.stereo,s.limit);
}
void Render::traceGL(const Scan& s,Target& dst){
    if(!geodesic.id)geodesic.load("geodesic.frag");
    dst.size(s.width,s.height,GL_RGBA32F,GL_NEAREST);dst.bind();
    const auto& p=geodesic;p.use();
    setCamera(p,s);
    triangle();
}
// On a steady camera the ray labelled by a particular pixel remains
// valid as the disc rotates. Trace the 2x2 subpixels in bounded bands
// with the same metric and lens. A partial map is never presented.
void Render::refineSurface(const Scan& scan,bool changed){
    stats.progress=0;
    stats.samples=1;
    if(changed){fineRows=edgePhase=slow=settledFrames=0;sampleBudget=4;}
    if(!scan.improve||!cuda||!scan.refine)return;
    if(changed&&!scan.complete)return;
    Scan fine=scan;fine.step=.05f;fine.limit=1024;fine.refine=4;
#ifdef UMBRA_CUDA
    if(edgePhase<edgeBatches){
        // Do not re-integrate 8.3 million central rays on the first
        // steady frame. The queue remains valid until the view changes.
        if(scan.complete){device->trace(fine,0,1);edgePhase=edgeBatches;}
        else device->trace(fine,edgePhase++,edgeBatches);
        stats.traced=true;
        if(!scan.complete)return;
    }
#endif
    const int w=scan.width*2,h=scan.height*2;
    if(scan.outer<=scan.inner||memoryLimited||w>maxSize||h>maxSize||size_t(w)*h>4*9437184)return;
    if(hw.vram && (hw.vram<5500||(!subpixels.id&&hw.vram-hw.used<1600)))return;
    if(fineRows<h){
        if(!subpixels.reserve(w,h,GL_RGBA32F,GL_NEAREST)){
            memoryLimited=true;
            std::cerr<<"Insufficient memory for subpixel cache. Keeping native integration.\n";
            return;
        }
        fine.width=w;fine.height=h;
        subpixels.bind();geodesic.use();setCamera(geodesic,fine);
        const int batch=scan.complete?h:std::min(h,std::max(32,1820000/w));
        const int count=std::min(h-fineRows,batch);
        glViewport(0,fineRows,w,count);triangle();
        fineRows+=count;
        stats.progress=float(fineRows)/h;
        if(fineRows<h||!scan.complete)return;
    }
    // On very close views the disc can fill the entire sensor.
    // Allow the asynchronous query history to settle, then ratchet
    // down once per sustained overrun without oscillating at rest.
    if(!scan.complete&&++settledFrames>3&&sampleBudget>1){
        slow=shadeMeter.last>13.65f?slow+1:std::max(0,slow-1);
        if(slow>=3){sampleBudget/=2;slow=settledFrames=0;}
    }
    stats.progress=1;
    stats.samples=scan.complete?4:sampleBudget;
}
void Render::integrateVolume(const Scan& s,double range,Target& dst,int row,int rows){
    if(!volume.id)volume.load("geodesic.frag","screen.vert","#define UMBRA_CORONA 1");
    dst.size(s.width,s.height,GL_RG32F);dst.bind();
    if(rows)glViewport(0,row,s.width,rows);
    volume.use();setCamera(volume,s);volume.f("uRange",range);triangle();
}
void Render::addVolume(const Scene& scene,const Scan& scan,Target& sensor){
    // A stationary, axisymmetric volume depends on the ray, never on
    // orbital phase or color. A lower-rate grid suffices during motion.
    if(scene.corona<=0.||scene.layer!=Layer::Thermal||scan.view.rain)return;
    const int w=sensor.w,h=sensor.h;
    const int divisor=(scene.corona<.035&&scan.outer>0.&&h>=1080)?3:2;
    if(!haloKey.same(scan)||haloRange!=scene.outer||volumeDivisor!=divisor||(volumeRows>0&&(integral.w!=w||integral.h!=h))){
        volumeRows=0;
        haloRange=scene.outer;haloKey=scan;volumeDivisor=divisor;
    }
    const bool finish=scan.complete||scan.step<.051f||scan.width>w;
    if(volumeRows==0&&!finish){
        Scan low=scan;
        low.width=std::max(1,scan.width/divisor);low.height=std::max(1,scan.height/divisor);
        low.step=.12f;
        integrateVolume(low,scene.outer,diffuse);
        volumeRows=-1;
    }
    if(finish||(scan.improve&&edgePhase>0)){
        volumeRows=std::max(0,volumeRows);
        if(volumeRows<h){
            Scan full=scan;full.width=w;full.height=h;full.step=.05f;full.limit=1024;
            int rows=finish?h-volumeRows:std::min(h-volumeRows,std::max(32,1480000/w));
            integrateVolume(full,scene.outer,integral,volumeRows,rows);
            volumeRows+=rows;
        }
    }
    if(!plasma.id)plasma.load("plasma.frag");
    sensor.bind();plasma.use();
    plasma.i("integral",0);plasma.i("planck",3);
    tex(0,volumeRows==h?integral.id:diffuse.id);tex(3,planck,GL_TEXTURE_1D);
    plasma.f("temperature",scene.paletteK*1.55);
    plasma.f("gain",scene.corona*scene.edd/.07);
    glEnable(GL_BLEND);glBlendFunc(GL_ONE,GL_ONE);
    triangle();glDisable(GL_BLEND);
}
// A periodic 3D field of correlated density and heating fluctuations.
// Store in material space. The observing time, local orbital shear and
// frequency factor are evaluated on the bent ray, never in screen space.
void Render::buildClouds(){
    constexpr int nx=256,ny=192,nz=96;
    GLuint fb=0;
    glGenTextures(1,&eddies);tex(0,eddies,GL_TEXTURE_3D);
    params(GL_TEXTURE_3D,GL_LINEAR,GL_REPEAT);
    glTexParameteri(GL_TEXTURE_3D,GL_TEXTURE_WRAP_R,GL_REPEAT);
    glTexImage3D(GL_TEXTURE_3D,0,GL_RGBA8,nx,ny,nz,0,GL_RGBA,GL_UNSIGNED_BYTE,nullptr);
    ensureGL("Allocating atmospheric fluctuations");
    Program medium;
    medium.load("clouds.frag");medium.use();
    glGenFramebuffers(1,&fb);glBindFramebuffer(GL_FRAMEBUFFER,fb);
    glViewport(0,0,nx,ny);
    for(int i=0;i<nz;++i){
        glFramebufferTextureLayer(GL_FRAMEBUFFER,GL_COLOR_ATTACHMENT0,eddies,0,i);
        if(!i&&glCheckFramebufferStatus(GL_FRAMEBUFFER)!=GL_FRAMEBUFFER_COMPLETE){
            glDeleteFramebuffers(1,&fb);
            throw std::runtime_error("Incomplete gas texture");
        }
        medium.f("altitude",(i+.5f)/nz);
        triangle();
    }
    glBindFramebuffer(GL_FRAMEBUFFER,0);
    glDeleteFramebuffers(1,&fb);
    glGenerateMipmap(GL_TEXTURE_3D);
    glTexParameteri(GL_TEXTURE_3D,GL_TEXTURE_MIN_FILTER,GL_LINEAR_MIPMAP_LINEAR);
    ensureGL("Building atmospheric fluctuations");
}
static void setFlow(const Program& p,const Scene& scene,double inner){
    p.f("spin",scene.spin);p.f("inner",inner);
    // Remove whole pairs of 104 M flow epochs before converting the
    // clock to float. Keep their azimuthal offsets modulo one turn.
    double pairs=std::floor(scene.time/208.);
    p.f("tNow",scene.time-208.*pairs);
    p.f("epochOffset",std::remainder(.763932*pairs,1.));
    p.f("exposureWindow",scene.shutter,scene.drift);
    p.f("phiCamera",wrapped(scene.view.phi));p.f("turbulence",scene.turbulence);
}
void Render::integrateGas(const Scene& scene,const Scan& scan,Target& target,bool test,int resolveSamples,int row,int rows){
    if(!eddies)buildClouds();
    auto& p=test?transportTest:resolveSamples?composite:atmosphere;
    if(!p.id){
        std::string flags="#define UMBRA_GAS 1\n";
        if(test)flags+="#define UMBRA_TEST 1\n";
        if(resolveSamples)flags+="#define UMBRA_RESOLVE 1\n";
        p.load("geodesic.frag","screen.vert",flags);
        p.use();p.i("clouds",11);p.i("flux",2);p.i("planck",3);
        p.i("skymap",0);p.i("starMap",9);p.i("flow",1);
    }
    updateTable(scene);
    if(!resolveSamples)target.size(scan.width,scan.height,test?GL_RGBA32F:GL_RGBA16F);
    target.bind();p.use();setCamera(p,scan);
    if(rows>0)glViewport(0,row,scan.width,rows);
    if(resolveSamples){
        tex(12,resolveSamples==1?filtered.id:cloud.id);p.i("gasLight",12);p.i("samplesPerPixel",resolveSamples);
    }
    tex(0,atlas);tex(9,stars);tex(11,eddies,GL_TEXTURE_3D);tex(1,flow.id);
    tex(2,flux,GL_TEXTURE_1D);tex(3,planck,GL_TEXTURE_1D);
    setFlow(p,scene,table.inner);
    auto m=strata::model(scene.spin,scene.outer,scene.edd,scene.heightScale,scene.gas);
    p.f("atmosphere",m.pressure,m.flare,m.depth,m.core);
    p.f("gasSource",table.inv_dx,1./table.peak,1.4025*scene.edd/.07,scene.paletteK*std::pow(scene.edd/.07,.355));
    p.f("uRange",scene.outer);p.f("ambient",scene.corona*scene.edd/.07,scene.sky,scene.paletteK*1.55);
    triangle();
}
bool Render::Still::matches(const Scene& n)const{
    // Scan::same already checked the lens, orbit, spin and disc radii.
    // Exposure and optical scatter are downstream of this HDR buffer.
    return valid&&scene.time==n.time&&scene.view.phi==n.view.phi&&scene.edd==n.edd&&
        scene.mass==n.mass&&scene.sky==n.sky&&scene.turbulence==n.turbulence&&
        scene.shutter==n.shutter&&scene.drift==n.drift&&scene.paletteK==n.paletteK&&
        scene.heightScale==n.heightScale&&scene.corona==n.corona&&scene.gas==n.gas&&
        scene.background==n.background;
}
bool Render::reuseGas(const Scene& scene,Scan& scan,bool changed,int w,int h){
    if(!scan.hold||!scene.hasGas()||scan.width<w||scan.height<h){
        still.valid=still.ready=false;still.rows=0;return false;
    }
    if(changed||!still.matches(scene)||primary.light.w!=w||primary.light.h!=h){
        still={scene,0,true,scan.complete||scan.width>w};
        return false;
    }
    if(still.ready)return true;
    // Keep the last complete live exposure on screen while tracing
    // successive bands. The last band and the primary detector resolve
    // together. Saving a frame bypasses the per-refresh work budget.
    Scan sample=scan;
    sample.width=w;sample.height=h;sample.step=.058f;sample.limit=1024;
    // Even bands keep the neighbouring fragments for dFdy together.
    // Split small windows too, to distribute compilation and resolve work.
    int batch=std::max(8,std::min(165000/w,(h+1)/2)&~1);
    int rows=scan.complete?h-still.rows:std::min(h-still.rows,batch);
    integrateGas(scene,sample,cloud,false,0,still.rows,rows);
    still.rows+=rows;
    if(still.rows<h)return true;
    still.ready=scan.complete=true;
    return false;
}
void Render::addGas(const Scene& scene,const Scan& s,Target& target){
    Scan sample=s;
    bool fine=s.complete||s.width>target.w;
    // Keep the number of participating-medium pixels monotone as
    // Adaptive reduces its grid. Never step back up at a size threshold.
    double scale=fine?1.:std::max(1./3.,std::min(.5,540./target.h));
    sample.width=std::max(1,int(std::lround(target.w*scale)));
    sample.height=std::max(1,int(std::lround(target.h*scale)));
    sample.step=fine?.058f:.135f;
    sample.limit=1024;
    if(!still.valid||still.rows<target.h)integrateGas(scene,sample,cloud);
    if(!fine){
        if(!reconstruct.id){
            reconstruct.load("reconstruct.frag","screen.vert",cuda?"#define CUDA_MAP 1":"");
            reconstruct.use();reconstruct.i("transfer",4);reconstruct.i("gasLight",12);
        }
        filtered.size(sample.width,sample.height);filtered.bind();reconstruct.use();
        if(cuda)tex(4,bufferTex,GL_TEXTURE_BUFFER);else tex(4,primary.transfer.id);
        tex(12,cloud.id);setCamera(reconstruct,s);
        triangle();
    }
    sample.width=target.w;sample.height=target.h;
    sample.step=fine?.046f:.108f;
    // The alpha channel carries the weight of the high-resolution
    // boundary term. RGB contains the other sources on this same path.
    glEnable(GL_BLEND);glBlendFunc(GL_ONE,GL_SRC_ALPHA);
    integrateGas(scene,sample,target,false,fine?4:1);
    glDisable(GL_BLEND);
}
void Render::prepareDetector(const Scan& s){
    edges=subrings=edgeSide=ringSide=0;
    // During motion use the primary sensor. When it settles, resolve
    // narrow subrings and discontinuous disc boundaries with an
    // independent, area-conserving quadrature on both backends.
    if(!s.refine||s.step>.051f)return;
    if(!mark.id)mark.load("mark.frag","screen.vert",cuda?"#define CUDA_MAP 1":"");
    int w=(s.width+3)/4,h=(s.height+3)/4;
    mask.size(w,h,GL_RG32F,GL_NEAREST);mask.bind();mark.use();
    if(cuda)tex(4,bufferTex,GL_TEXTURE_BUFFER);else tex(4,primary.transfer.id);
    mark.i("transfer",4);mark.f("resolution",s.width,s.height);
    triangle();
    std::vector<std::array<float,2>> bits(size_t(w)*h);
    glReadPixels(0,0,w,h,GL_RG,GL_FLOAT,bits.data());
    ensureGL("Collecting photometer boundaries");
    // Keep the compact ray atlas within 64 MiB. If every pixel needs
    // subdivision and the atlas cannot fit, keep the primary measurement.
    constexpr int budget=4194304;
    std::vector<std::array<float,2>> pixels,fine;
    for(int i=0;i<w*h;i++){
        if(!bits[i][0])continue;
        int word=int(bits[i][0]);
        for(int j=0;j<16;j++){
            if(!(word&(1<<j)))continue;
            if(pixels.size()+fine.size()>=budget/4)return;
            auto& list=(int(bits[i][1])&(1<<j))?fine:pixels;
            list.push_back({float((i%w)*4+j%4),float((i/w)*4+j/4)});
        }
    }
    if(pixels.empty()&&fine.empty())return;
    edges=int(pixels.size());subrings=int(fine.size());
    pixels.insert(pixels.end(),fine.begin(),fine.end());
    // Prioritize pixels adjacent to the faint high-order images. Maintain
    // at least two samples per axis in both groups, without double counts.
    int upper=clamp(int(std::ceil(6500./s.height)),2,8);
    edgeSide=std::min(upper,int(std::sqrt(budget/(edges+subrings))));
    ringSide=std::min(32,int(std::sqrt((budget-edges*sq(edgeSide))/std::max(subrings,1))));
    int rows=(edges+subrings+2047)/2048;
    pixels.resize(size_t(rows)*2048);
    parents.size(2048,rows,GL_RG32F,GL_NEAREST);tex(6,parents.id);
    glTexSubImage2D(GL_TEXTURE_2D,0,0,0,2048,rows,GL_RG,GL_FLOAT,pixels.data());
    if(!subray.id)subray.load("subray.frag");
    int count=extraRays();
    bundles.size(2048,(count+2047)/2048,GL_RGBA32F,GL_NEAREST);
    bundles.bind();subray.use();setCamera(subray,s);
    subray.i("parents",6);subray.i("count",count);
    glUniform3i(subray.loc("grid"),edges,edgeSide,ringSide);
    triangle();
    ensureGL("Resolving photometer subrays");
}
void Render::photometer(const Scene& scene,const Scan& s){
    // A change in time or camera azimuth just slides the cursor through
    // this response. Reuse all the image orders for the rest of the orbit.
    if(measuredRadius==scene.emitter&&measured.same(s))return;
    if(!measured.same(s))prepareDetector(s);
    if(!collect.id)
        collect.load("collect.frag","collect.vert",cuda?"#define CUDA_MAP 1":"");
    histogram.size(echo::bins,echo::orders,GL_RGBA32F,GL_NEAREST);
    histogram.bind();
    glClearColor(0,0,0,0);glClear(GL_COLOR_BUFFER_BIT);
    collect.use();
    if(cuda)tex(4,bufferTex,GL_TEXTURE_BUFFER);else tex(4,primary.transfer.id);
    collect.i("transfer",4);
    tex(6,parents.id);tex(7,mask.id);tex(8,bundles.id);
    collect.i("parents",6);collect.i("mask",7);collect.i("bundles",8);
    collect.f("resolution",s.width,s.height);
    collect.f("lens",s.aspect,s.view.axes().tanHalf,s.shiftX,s.shiftY);
    collect.f("source",scene.emitter,orbit::omega(scene.emitter,s.spin),echo::sigma,echo::cutoff);
    collect.f("bins",echo::bins);
    glEnable(GL_BLEND);glBlendFunc(GL_ONE,GL_ONE);
    collect.i("detectorPass",extraRays()?-1:0);
    glDrawArrays(GL_POINTS,0,2*s.width*s.height);
    if(extraRays()){
        collect.i("detectorPass",1);
        glUniform3i(collect.loc("grid"),edges,edgeSide,ringSide);
        glDrawArrays(GL_POINTS,0,2*extraRays());
    }
    glDisable(GL_BLEND);
    std::vector<RayValue> sums(echo::bins*echo::orders);
    glReadPixels(0,0,echo::bins,echo::orders,GL_RGBA,GL_FLOAT,sums.data());
    ensureGL("Measuring the light curve");
    curve.build(sums);
    measured=s;measuredRadius=scene.emitter;
}
void Render::shadeSources(const Scene& scene,const Scan& s,int w,int h,bool telescope){
    auto& path=telescope?remote:primary;
    const int W=s.width,H=s.height;
    const bool useCuda=cuda&&!telescope;
    const bool multi=W>w||H>h;
    auto& output=multi?path.oversampled:path.light;
    output.size(W,H);output.bind();
    auto shade=[&](const Program& p,bool local){
        p.use();tex(9,stars);tex(0,atlas);tex(1,flow.id);tex(2,flux,GL_TEXTURE_1D);tex(3,planck,GL_TEXTURE_1D);
        if(useCuda)tex(4,bufferTex,GL_TEXTURE_BUFFER);else tex(4,path.transfer.id);
        tex(5,visible,GL_TEXTURE_1D);
        double temperature=disk::temperature(table.peak,scene.mass,scene.edd,scene.spin);
        p.i("width",W);p.i("height",H);p.i("layer",int(scene.layer));
        p.i("atmosphereEnabled",scene.hasGas());
        p.f("outer",table.outer);p.f("invDx",table.inv_dx);p.f("peakQ",table.peak);p.f("peakT",temperature);
        setFlow(p,scene,table.inner);
        p.f("skyGain",scene.sky*std::sqrt(scene.background));p.f("diskGain",1.4025*scene.edd/.07);
        p.f("emitter",scene.emitter,scene.emitter>0.?orbit::omega(scene.emitter,s.spin):0.,
            scene.emitterPhase,echo::sigma);
        p.f("backdrop",scene.background,echo::cutoff);
        // Auto-range the spectral instrument for the tremendous range of
        // mass scales. Mass-specific surface temperatures remain in kelvin.
        double reference=disk::temperature(table.peak,scene.mass,.07,scene.spin);
        p.f("tempScale",1./reference);p.f("paletteK",scene.paletteK);
        p.f("visibleGain",.65*photometry::inverse_y(reference));
        if(local){
            if(useCuda)p.i("mapBase",W*H);
            else{setCamera(p,s);p.i("subdivisions",s.refine);}
        }
        triangle();
    };
    if(!telescope && stats.samples>1){
        tex(10,subpixels.id);surface.use();surface.i("taps",stats.samples);
        shade(surface,false);
    }else shade(useCuda?bufferShade:radiance,false);
    if(s.refine>0){
        auto& program=useCuda?refineBuffer:refine;
        if(!program.id){
            std::string flags="#define UMBRA_REFINE 1\n";
            if(useCuda)flags+="#define CUDA_MAP 1\n";
            program.load("radiance.frag","screen.vert",flags);
            samplers(program);
        }
        shade(program,true);
    }
    if(multi){
        // Exact box average at two times the linear display resolution.
        path.light.size(w,h);
        glBindFramebuffer(GL_READ_FRAMEBUFFER,output.fb);
        glBindFramebuffer(GL_DRAW_FRAMEBUFFER,path.light.fb);
        glBlitFramebuffer(0,0,W,H,0,0,w,h,GL_COLOR_BUFFER_BIT,GL_LINEAR);
    }
    if(!telescope){
        if(scene.hasGas())addGas(scene,s,path.light);
        else addVolume(scene,s,path.light);
    }
}
const Target& Render::render(const Scene& scene,const Scan& input,int w,int h,bool telescope,int combinedWidth){
    Scan s=input;
    auto& path=telescope?remote:primary;
    bool useCuda=cuda&&!telescope;
    glBindVertexArray(vao);glDisable(GL_BLEND);glDisable(GL_SCISSOR_TEST);
    int W=s.width,H=s.height;
    bool changed=!path.valid||!path.previous.same(s);
    if(!telescope){stats.w=W;stats.h=H;stats.traced=changed;}
    if(changed){
#ifdef UMBRA_CUDA
        if(useCuda){
            device->allocate(std::max(size_t(w)*h,size_t(W)*H));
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
    if(!telescope&&scene.emitter>0.)photometer(scene,s);
    if(!telescope){
        // Keep CUDA handoffs out of the OpenGL lighting timer.
        const bool frozen=still.ready&&s.hold&&!changed&&scene.hasGas()&&still.matches(scene)&&
            primary.light.w==w&&primary.light.h==h&&s.width>=w&&s.height>=h;
        const bool edges=!frozen&&s.improve&&useCuda&&(changed||edgePhase<edgeBatches);
        if(edges)refineSurface(s,changed);
        shadeMeter.start();
        if(!frozen&&!edges)refineSurface(s,changed);
    }
    updateTable(scene);
    const bool cached=!telescope&&reuseGas(scene,s,changed,w,h);
    if(!cached){
        if(!telescope&&still.valid&&still.rows==h&&s.complete&&s.improve){
            // Respect the memory guard if the subpixel target did not fit.
            sampleBudget=4;
            refineSurface(s,false);
        }
        shadeSources(scene,s,w,h,telescope);
    }
    W=path.light.w;H=path.light.h;
    const bool photograph=scene.layer==Layer::Thermal||scene.layer==Layer::Visible;
    float opt=photograph?float(scene.optics)*.45f:0.f;
    float norm=0.f;
    constexpr float weight=1.115f;
    if(opt>0){
        int levels=clamp(int(std::log2(H))-3,3,8);
        int x=W,y=H;
        // Scale the blurred branch before its additive passes. This
        // keeps even a highly blueshifted sky within half-float range.
        for(int i=0;i<levels;i++)norm=1.f+weight*norm;
        down.use();
        for(int i=0;i<levels;i++){
            x=std::max(1,x/2);y=std::max(1,y/2);
            auto& b=path.blur[i];
            b.size(x,y);b.bind();
            down.f("gain",i==0?1.f/norm:1.f);
            tex(0,i==0?path.light.id:path.blur[i-1].id);triangle();
        }
        glEnable(GL_BLEND);glBlendFunc(GL_ONE,GL_ONE);up.use();up.f("weight",weight);
        for(int i=levels-2;i>=0;i--){
            path.blur[i].bind();tex(0,path.blur[i+1].id);triangle();
        }
        glDisable(GL_BLEND);
    }
    // The other view fills the reserved region after this pass. Keep
    // each lens's glare and reconstruction on its own side of the seam.
    path.display.size(std::max(w,combinedWidth),h,GL_RGBA8);path.display.bind();
    if(combinedWidth>w)glViewport(0,0,w,h);
    develop.use();tex(0,path.light.id);tex(1,path.blur[0].id);
    develop.f("optical",opt);
    develop.i("thermal",int(scene.layer==Layer::Thermal));
    develop.i("upscale",int(W!=w||H!=h));
    develop.f("exposure",photograph?std::exp2(scene.exposure):1.f);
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
Snapshot::Snapshot(const Target& image):w(image.w),h(image.h),pixels(size_t(w)*h*4){
    image.bind();
    glReadPixels(0,0,w,h,GL_RGBA,GL_UNSIGNED_BYTE,pixels.data());
    ensureGL("Frame capture");
}
void Snapshot::write(const fs::path& path)const{
    if(!path.parent_path().empty())fs::create_directories(path.parent_path());
    FILE* file=nullptr;
#if defined(_MSC_VER)
    _wfopen_s(&file,path.c_str(),L"wb");
#elif defined(_WIN32)
    file=_wfopen(path.c_str(),L"wb");
#else
    file=std::fopen(path.c_str(),"wb");
#endif
    if(!file)throw std::runtime_error("Could not create the image.");
    png_image out{};
    out.version=PNG_IMAGE_VERSION;out.width=w;out.height=h;
    out.format=PNG_FORMAT_RGB;out.flags=PNG_IMAGE_FLAG_FAST;
    // Compositing the HUD can leave fractional alpha in the attachment.
    // Save the final opaque color with no desktop or camera metadata.
    std::vector<unsigned char> rgb(size_t(w)*h*3);
    for(size_t i=0,j=0;i<pixels.size();i+=4){
        rgb[j++]=pixels[i];rgb[j++]=pixels[i+1];rgb[j++]=pixels[i+2];
    }
    bool ok=png_image_write_to_stdio(&out,file,0,rgb.data(),-3*w,nullptr)!=0;
    png_image_free(&out);
    if(std::fclose(file)||!ok)throw std::runtime_error("Could not save the image.");
}
}
