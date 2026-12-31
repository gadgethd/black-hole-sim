#pragma once
#include "engine.hpp"
#include "gl.hpp"
#include "disk.hpp"
#include "echo.hpp"
#include <memory>
#include <array>

namespace umbra {
struct GpuMeter {
    static constexpr int count=6;
    GLuint q[count]{};
    int head=0,queued=0;
    bool active=false;
    float last=0;
    GpuMeter();
    ~GpuMeter();
    void start();
    void finish();
    float poll(bool sync=false);
};
struct OpticalPath {
    Target transfer,light,display,oversampled;
    Target blur[8];
    Scan previous{};
    bool valid=false;
};
struct RenderStats {
    int w=0,h=0;
    float traceMs=0,shadeMs=0;
    bool traced=false;
};
struct Render {
    GLuint vao=0,atlas=0,flux=0,planck=0,visible=0,bufferTex=0;
    Target flow;
    Program gas,radiance,bufferShade,refine,refineBuffer,down,up,develop,geodesic;
    Program collect,mark,subray;
    Target histogram,mask,parents,bundles;
    echo::Curve curve;
    Scan measured{};
    double measuredRadius=0;
    int edges=0,subrings=0,edgeSide=0,ringSide=0;
    int extraRays() const {return edges*sq(edgeSide)+subrings*sq(ringSide);}
    int maxSize=0;
    GpuMeter traceMeter,shadeMeter;
    OpticalPath primary,remote;
    disk::DiskTable table;
    double tableSpin=-2;
    Hardware hw;
    RenderStats stats;
    bool cuda=false;
#ifdef UMBRA_CUDA
    std::unique_ptr<Integrator> device;
#endif
    explicit Render(bool allowCuda);
    ~Render();
    void sensors();
    void updateTable(const Scene& scene);
    Scan prepare(const Scene& scene,int width,int height,float scale,Quality quality,
                 float dx=0,float dy=0) const;
    const Target& render(const Scene& scene,const Scan& scan,int w,int h,bool telescope=false,
                         int combinedWidth=0);
    void traceGL(const Scan& scan,Target& target);
    void photometer(const Scene& scene,const Scan& scan);
    void prepareDetector(const Scan& scan);
    void measure(bool sync);
    std::vector<RayValue> readback(const Scan& scan,bool gpu);
    void present();
};
// Only the initial readback touches the GL context. The pixel buffer
// owns all its data, so it is safe to encode it on another thread.
struct Snapshot {
    int w,h;
    std::vector<unsigned char> pixels;
    explicit Snapshot(const Target& image);
    void write(const fs::path& path) const;
};
inline void savePNG(const fs::path& path,const Target& image){ Snapshot(image).write(path); }
}
