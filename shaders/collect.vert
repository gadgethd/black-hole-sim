#version 410 core
// Split each ray between the two bracketing angular bins.
// Their weights conserve both total energy and the local mean phase.
#ifdef CUDA_MAP
uniform samplerBuffer transfer;
#else
uniform sampler2D transfer;
#endif
uniform vec2 resolution;
uniform vec4 lens;          // aspect, tan(fov / 2), x shift, y shift
uniform vec4 source;        // radius, angular rate, relative width, cutoff
uniform float bins;
#include "quadrature.glsl"
uniform sampler2D mask, bundles;
uniform int detectorPass; // 0 uses all primaries, -1 excludes refined pixels, +1 uses bundles
out vec3 moment;
const float tau=6.283185307179586;
void main(){
    gl_Position=vec4(-2.,0.,0.,1.);
    gl_PointSize=1.;
    moment=vec3(0.);
    int id=gl_VertexID/2;
    vec2 sensor;
    vec4 h;
    float area=1.;
    if(detectorPass>0){
        sensor=detectorPosition(id,area);
        h=texelFetch(bundles,ivec2(id%2048,id/2048),0);
    }else{
        ivec2 p=ivec2(id%int(resolution.x),id/int(resolution.x));
        if(detectorPass<0){
            int bits=int(texelFetch(mask,p/4,0).r);
            if((bits&(1<<((p.y%4)*4+p.x%4)))!=0)return;
        }
        sensor=vec2(p)+.5;
#ifdef CUDA_MAP
        h=texelFetch(transfer,id);
#else
        h=texelFetch(transfer,p,0);
#endif
    }
    if(!(h.w>0.))return;
    float dr=(h.x-source.x)/(source.x*source.z);
    if(abs(dr)>source.w)return;
    float order=round(h.y/8.);
    float phi=h.y-order*8.+source.y*h.z;
    float coordinate=fract(phi/tau)*bins;
    float side=float(gl_VertexID&1);
    float bin=mod(floor(coordinate)+side,bins);
    float portion=1.-abs(side-fract(coordinate));

    // Orthogonal projected solid angle of a pinhole detector element.
    vec2 stepXY=2.*lens.y*vec2(lens.x,1.)/resolution;
    vec2 xy=stepXY*(sensor-resolution*.5)+lens.y*lens.zw;
    float z=1.+dot(xy,xy);
    float g2=h.w*h.w;
    float weight=exp(-.5*dr*dr)*g2*g2*stepXY.x*stepXY.y/(z*z);
    moment=area*portion*weight*vec3(1.,h.z,h.w);
    gl_Position=vec4(2.*(vec2(bin,min(order,2.))+.5)/vec2(bins,3.)-1.,0.,1.);
}
