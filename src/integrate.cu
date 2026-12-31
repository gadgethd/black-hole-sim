#define GL_GLEXT_PROTOTYPES
#include <GL/gl.h>
#include <cuda_gl_interop.h>
#include <cuda_runtime.h>
#ifdef UMBRA_NVML
#include <nvml.h>
#include <unistd.h>
#endif
#include "engine.hpp"
#include "geodesic.cuh"
#include <cstdio>
#include <stdexcept>
#include <memory>
#include <type_traits>

namespace umbra {
namespace {
void check(cudaError_t err, const char* op) {
    if(err!=cudaSuccess)
        throw std::runtime_error(std::string(op)+" failed — "+cudaGetErrorString(err));
}
#define CU(op) check((op),#op)
struct Projection {
    float3 front,right,up;
    float scale,aspect,dx,dy;
    int width,height,stereo;
    float photosphere;
};
// A ray is located by pixel-center coordinates, including fractional
// offsets for the subpixel quadrature at a caustic or a silhouette.
template<bool Elevated>
__device__ __forceinline__ float4 integrateRay(float x,float y,gr::Camera<float> camera,
        Projection lens,float inner,float outer,float step,int limit) {
    float u=((2.0f*x+1.0f)/lens.width-1.0f)*lens.aspect+lens.dx;
    float v=(2.0f*y+1.0f)/lens.height-1.0f+lens.dy;
    u*=lens.scale; v*=lens.scale;
    float q=u*u+v*v;
    float r=lens.stereo ? 1.f/(1.f+q) : rsqrtf(1.f+q);
    float f=lens.stereo ? (1.f-q)*r : r;
    float s=lens.stereo ? 2.f*r : r;
    gr::Vec3<float> d{
        f*lens.front.x+s*(u*lens.right.x+v*lens.up.x),
        f*lens.front.y+s*(u*lens.right.y+v*lens.up.y),
        f*lens.front.z+s*(u*lens.right.z+v*lens.up.z)
    };
    auto h=gr::trace(camera,d,inner,outer,step,limit,{},Elevated?lens.photosphere:0.f);
    float4 value=make_float4(h.kind==3?-1.f:0.f,0.f,0.f,0.f);
    if(h.kind==1) {
        float phi=h.phi-6.28318530718f*nearbyintf(h.phi*0.15915494309f);
        value=make_float4(h.r,phi+8.f*h.order,h.dt,h.g);
    }
    if(h.kind==2) value=make_float4(h.sky.x,h.sky.y,h.sky.z,-h.g);
    return value;
}
template<bool Elevated>
__global__ void integrate(float4* __restrict__ out,gr::Camera<float> camera,Projection lens,
                          float inner,float outer,float step,int limit) {
    int x=blockIdx.x*blockDim.x+threadIdx.x,y=blockIdx.y*blockDim.y+threadIdx.y;
    if(x<lens.width&&y<lens.height)
        out[y*lens.width+x]=integrateRay<Elevated>(x,y,camera,lens,inner,outer,step,limit);
}

// Compact sharp changes in the transfer map on the device. The selected
// samples can be reused across changes to azimuth, time or disk heating.
__device__ __forceinline__ bool split(float4 a,float4 b){
    if((a.w>0.f)!=(b.w>0.f)||(a.w<0.f)!=(b.w<0.f))return true;
    if(a.w<0.f)return a.x*b.x+a.y*b.y+a.z*b.z<.999f;
    if(a.w==0.f)return false;
    if(nearbyintf(a.y/8.f)!=nearbyintf(b.y/8.f))return true;
    float angle=fabsf(a.y-b.y);
    return fabsf(a.x-b.x)>.036f*fminf(a.x,b.x)||fminf(angle,6.28318530718f-angle)>.058f;
}
__global__ void selectBundles(const float4* __restrict__ data,unsigned* __restrict__ queue,
        int w,int h,unsigned capacity){
    int x=blockIdx.x*blockDim.x+threadIdx.x,y=blockIdx.y*blockDim.y+threadIdx.y;
    if(x>=w||y>=h)return;
    int p=y*w+x;
    float4 c=data[p];
    if((c.w>0.f&&nearbyintf(c.y/8.f)>=2.f)||
       (x>0&&split(c,data[p-1]))||(x+1<w&&split(c,data[p+1]))||
       (y>0&&split(c,data[p-w]))||(y+1<h&&split(c,data[p+w]))){
        unsigned rank=atomicAdd(queue,1u);
        if(rank<capacity/4)queue[1+rank]=p;
    }
}
template<bool Elevated>
__global__ void refineBundles(float4* __restrict__ data,const unsigned* __restrict__ queue,
        unsigned capacity,gr::Camera<float> camera,Projection lens,float inner,float outer,
        float step,int limit,unsigned divisions,unsigned batch,unsigned batches){
    unsigned count=queue[0];
    if(!count||count>capacity/4)return;
    while(divisions>1&&count>capacity/(4*divisions*divisions))divisions>>=1;
    unsigned samples=4*divisions*divisions;
    int n=lens.width*lens.height;
    float* lookup=reinterpret_cast<float*>(data+n);
    float4* results=data+n+(n+3)/4;
    // Expand the short bundles from the end of the queue backwards. At
    // every handoff to OpenGL, the larger bundles of processed ranks
    // cannot overlap the four-ray bundles of any pending rank. Neither
    // CUDA nor OpenGL reads the old values being replaced in this batch.
    unsigned lo=batches?count*(batches-batch-1)/batches:0;
    unsigned hi=batches?count*(batches-batch)/batches:count;
    for(unsigned i=lo*samples+blockIdx.x*blockDim.x+threadIdx.x;i<hi*samples;i+=blockDim.x*gridDim.x){
        int p=queue[1+i/samples];
        unsigned j=i%samples;
        int x=p%lens.width,y=p/lens.width;
        unsigned bx=(j/4)%divisions,by=(j/4)/divisions;
        float d=.5f/divisions;
        float dx=(2*bx+(j&1)+.5f)*d-.5f,dy=(2*by+((j>>1)&1)+.5f)*d-.5f;
        // Store indices rather than byte offsets, all are exactly
        // representable as 24-bit integers. Zero means one central ray.
        if(j==0)lookup[p]=float(1+4*(i/samples)+(divisions==4?2:divisions==2?1:0));
        results[i]=integrateRay<Elevated>(x+dx,y+dy,camera,lens,inner,outer,step,limit);
    }
}
float3 xyz(V v){return make_float3(float(v.x),float(v.y),float(v.z));}
}

struct Integrator::Impl {
    GLuint id=0;
    cudaGraphicsResource *resource=nullptr;
    cudaEvent_t start{},stop{};
    size_t capacity=0;
    unsigned extra=0;
    unsigned* queue=nullptr;
    bool pending=false;
    float last=0;
#ifdef UMBRA_NVML
    nvmlDevice_t nv=nullptr;
    bool haveNVML=false;
#endif
    void release(){
        if(resource)cudaGraphicsUnregisterResource(resource);
        if(id)glDeleteBuffers(1,&id);
        if(queue)cudaFree(queue);
        queue=nullptr;extra=0;
        id=0;resource=nullptr;capacity=0;
    }
    ~Impl(){
        release();
        if(start)cudaEventDestroy(start);
        if(stop)cudaEventDestroy(stop);
#ifdef UMBRA_NVML
        if(haveNVML)nvmlShutdown();
#endif
    }
};
Integrator::Integrator():p(nullptr) {
    auto storage=std::make_unique<Impl>();
    p=storage.get();
    unsigned count=0;
    int device=-1;
    CU(cudaGLGetDevices(&count,&device,1,cudaGLDeviceListCurrentFrame));
    if(!count)throw std::runtime_error("No CUDA device shares the OpenGL display. Use the NVIDIA driver.");
    CU(cudaSetDevice(device));
    // Detect a binary built for a newer compute capability before the
    // first frame so an older GPU can use the portable backend.
    cudaFuncAttributes kernel{};
    CU(cudaFuncGetAttributes(&kernel,integrate<false>));
    cudaDeviceProp prop;
    CU(cudaGetDeviceProperties(&prop,device));
    card.name=prop.name;card.major=prop.major;card.minor=prop.minor;
    card.vram=int(prop.totalGlobalMem>>20);
    CU(cudaEventCreate(&p->start));
    CU(cudaEventCreate(&p->stop));
    card.driver=reinterpret_cast<const char*>(glGetString(GL_VERSION));
#ifdef UMBRA_NVML
    p->haveNVML=(nvmlInit_v2()==NVML_SUCCESS);
    if(p->haveNVML){
        char pci[48]={},driver[96]={};
        CU(cudaDeviceGetPCIBusId(pci,sizeof pci,device));
        if(nvmlDeviceGetHandleByPciBusId_v2(pci,&p->nv)!=NVML_SUCCESS)p->nv=nullptr;
        if(nvmlSystemGetDriverVersion(driver,sizeof driver)==NVML_SUCCESS)card.driver=driver;
    }
#endif
    updateSensor();
    storage.release();
}
Integrator::~Integrator(){delete p;}
void Integrator::updateSensor(){
#ifdef UMBRA_NVML
    if(p->nv){
        nvmlUtilization_t u{};
        nvmlMemory_t m{};
        unsigned t=0;
        if(nvmlDeviceGetUtilizationRates(p->nv,&u)==NVML_SUCCESS)card.gpu=int(u.gpu);
        if(nvmlDeviceGetMemoryInfo(p->nv,&m)==NVML_SUCCESS){card.used=int(m.used>>20);card.vram=int(m.total>>20);}
        if(nvmlDeviceGetTemperature(p->nv,NVML_TEMPERATURE_GPU,&t)==NVML_SUCCESS)card.temp=int(t);
        if(nvmlDeviceGetPowerUsage(p->nv,&t)==NVML_SUCCESS)card.watts=int(t/1000);
        nvmlProcessInfo_t processes[64]{};
        unsigned n=64;
        if(nvmlDeviceGetComputeRunningProcesses_v3(p->nv,&n,processes)==NVML_SUCCESS)
            for(unsigned i=0;i<n;++i)
                if(processes[i].pid==unsigned(getpid()) && processes[i].usedGpuMemory!=static_cast<unsigned long long>(NVML_VALUE_NOT_AVAILABLE))
                    card.appUsed=int(processes[i].usedGpuMemory>>20);
        return;
    }
#endif
    size_t freeBytes,totalBytes;
    if(cudaMemGetInfo(&freeBytes,&totalBytes)==cudaSuccess)card.used=int((totalBytes-freeBytes)>>20);
}
void Integrator::allocate(size_t pixels){
    if(pixels<=p->capacity)return;
    p->release();
    glGenBuffers(1,&p->id); glBindBuffer(GL_TEXTURE_BUFFER,p->id);
    // Keep a bounded sparse atlas. The default 4K grid can store
    // 131k pixels at 8x8 or two million at 2x2 beyond its primary rays.
    p->extra=unsigned(std::clamp<size_t>(pixels,1048576,8388608));
    size_t entries=pixels+(pixels+3)/4+p->extra;
    glBufferData(GL_TEXTURE_BUFFER,GLsizeiptr(entries*sizeof(float4)),nullptr,GL_DYNAMIC_COPY);
    CU(cudaMalloc(&p->queue,(1+p->extra/4)*sizeof(unsigned)));
    CU(cudaGraphicsGLRegisterBuffer(&p->resource,p->id,cudaGraphicsRegisterFlagsNone));
    p->capacity=pixels;
}
unsigned Integrator::buffer() const{return p->id;}
void Integrator::trace(const Scan& scan,unsigned batch,unsigned batches){
    allocate(size_t(scan.width)*scan.height);
    auto axes=scan.view.axes();
    Projection proj{xyz(axes.forward),xyz(axes.right),xyz(axes.up),float(axes.tanHalf),scan.aspect,
        scan.shiftX,scan.shiftY,scan.width,scan.height,scan.view.stereo,scan.photosphere};
    auto cam=gr::gpuCamera(scan.view.r,scan.spin,scan.view.theta,scan.view.rain);
    CU(cudaGraphicsMapResources(1,&p->resource));
    float4* pixels=nullptr;
    size_t bytes;
    CU(cudaGraphicsResourceGetMappedPointer(reinterpret_cast<void**>(&pixels),&bytes,p->resource));
    milliseconds(true);
    CU(cudaEventRecord(p->start));
    // Tall tiles keep neighboring warps coherent on narrow images and
    // the physically long trajectories seen by a plunging camera.
    dim3 block=(scan.view.rain||scan.photosphere>0)?dim3(8,16):dim3(16,8);
    dim3 grid((scan.width+block.x-1)/block.x,(scan.height+block.y-1)/block.y);
    // Separate kernel specializations keep the thin path free of
    // photosphere searches and their additional register pressure.
    auto launch=[&](auto enabled){
        constexpr bool raised=decltype(enabled)::value;
        if(!batches){
            integrate<raised><<<grid,block>>>(pixels,cam,proj,float(scan.inner),float(scan.outer),scan.step,scan.limit);
            CU(cudaGetLastError());
        }
        if(!scan.refine)return;
        if(!batches){
            size_t n=size_t(scan.width)*scan.height;
            CU(cudaMemsetAsync(p->queue,0,sizeof(unsigned)));
            CU(cudaMemsetAsync(pixels+n,0,((n+3)/4)*sizeof(float4)));
            selectBundles<<<grid,block>>>(pixels,p->queue,scan.width,scan.height,p->extra);
            CU(cudaGetLastError());
        }
        refineBundles<raised><<<1024,128>>>(pixels,p->queue,p->extra,cam,proj,
            float(scan.inner),float(scan.outer),scan.step,scan.limit,unsigned(scan.refine),batch,batches);
        CU(cudaGetLastError());
    };
    if (scan.photosphere>0 && scan.outer>scan.inner) launch(std::true_type{});
    else launch(std::false_type{});
    CU(cudaEventRecord(p->stop));
    p->pending=true;
    CU(cudaGraphicsUnmapResources(1,&p->resource));
}
float Integrator::milliseconds(bool sync){
    if(!p->pending)return p->last;
    if(!sync && cudaEventQuery(p->stop)==cudaErrorNotReady)return p->last;
    CU(cudaEventSynchronize(p->stop));
    CU(cudaEventElapsedTime(&p->last,p->start,p->stop));
    p->pending=false;
    return p->last;
}
std::vector<RayValue> Integrator::read(int count) const {
    std::vector<RayValue> rays(count);
    glBindBuffer(GL_TEXTURE_BUFFER,p->id);
    glGetBufferSubData(GL_TEXTURE_BUFFER,0,GLsizeiptr(sizeof(RayValue)*count),rays.data());
    return rays;
}
}
