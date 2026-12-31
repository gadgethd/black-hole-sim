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
};
// One entry per screen sample. The map is reusable when only the time,
// exposure, azimuth or thermodynamics change. No host-side pixel copies.
__global__ void integrate(float4* __restrict__ out, gr::Camera<float> camera, Projection lens,
                          float inner,float outer,float step,int limit) {
    int x=blockIdx.x*blockDim.x+threadIdx.x, y=blockIdx.y*blockDim.y+threadIdx.y;
    if(x>=lens.width||y>=lens.height) return;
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
    auto h=gr::trace(camera,d,inner,outer,step,limit);
    float4 value=make_float4(h.kind==3?-1.f:0.f,0.f,0.f,0.f);
    if(h.kind==1) {
        float phi=h.phi-6.28318530718f*nearbyintf(h.phi*0.15915494309f);
        value=make_float4(h.r,phi+8.f*h.order,h.dt,h.g);
    }
    if(h.kind==2) value=make_float4(h.sky.x,h.sky.y,h.sky.z,-h.g);
    out[y*lens.width+x]=value;
}
float3 xyz(V v){return make_float3(float(v.x),float(v.y),float(v.z));}
}

struct Integrator::Impl {
    GLuint id=0;
    cudaGraphicsResource *resource=nullptr;
    cudaEvent_t start{},stop{};
    size_t capacity=0;
    bool pending=false;
    float last=0;
#ifdef UMBRA_NVML
    nvmlDevice_t nv=nullptr;
    bool haveNVML=false;
#endif
    void release(){
        if(resource)cudaGraphicsUnregisterResource(resource);
        if(id)glDeleteBuffers(1,&id);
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
Integrator::Integrator():p(new Impl) {
    unsigned count=0;
    int device=-1;
    CU(cudaGLGetDevices(&count,&device,1,cudaGLDeviceListCurrentFrame));
    if(!count)throw std::runtime_error("No CUDA device shares the OpenGL display. Use the NVIDIA driver.");
    CU(cudaSetDevice(device));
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
    glBufferData(GL_TEXTURE_BUFFER,GLsizeiptr(pixels*sizeof(float4)),nullptr,GL_DYNAMIC_COPY);
    CU(cudaGraphicsGLRegisterBuffer(&p->resource,p->id,cudaGraphicsRegisterFlagsWriteDiscard));
    p->capacity=pixels;
}
unsigned Integrator::buffer() const{return p->id;}
void Integrator::trace(const Scan& scan){
    allocate(size_t(scan.width)*scan.height);
    auto axes=scan.view.axes();
    Projection proj{xyz(axes.forward),xyz(axes.right),xyz(axes.up),float(axes.tanHalf),scan.aspect,
        scan.shiftX,scan.shiftY,scan.width,scan.height,scan.view.stereo};
    auto cam=gr::camera(float(scan.view.r),float(scan.spin),float(scan.view.theta),0.f,scan.view.rain);
    CU(cudaGraphicsMapResources(1,&p->resource));
    float4* pixels=nullptr;
    size_t bytes;
    CU(cudaGraphicsResourceGetMappedPointer(reinterpret_cast<void**>(&pixels),&bytes,p->resource));
    milliseconds(true);
    CU(cudaEventRecord(p->start));
    dim3 block(16,8);
    dim3 grid((scan.width+block.x-1)/block.x,(scan.height+block.y-1)/block.y);
    integrate<<<grid,block>>>(pixels,cam,proj,float(scan.inner),float(scan.outer),scan.step,scan.limit);
    CU(cudaGetLastError());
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
