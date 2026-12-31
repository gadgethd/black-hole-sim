#version 410 core
#ifdef UMBRA_REFINE
#ifdef CUDA_MAP
uniform int mapBase;
#else
#include "geodesic.frag"
uniform int subdivisions;
#endif
#endif
layout(location=0) out vec3 hdr;
#ifdef CUDA_MAP
uniform samplerBuffer transfer;
#else
uniform sampler2D transfer;
#endif
uniform sampler2D skymap;
uniform sampler2D flow;
uniform sampler1D flux;
uniform sampler1D planck;
uniform sampler1D visibleLut;
uniform float visibleGain;
uniform int width, height, layer;
uniform float epochOffset;
uniform float spin, inner, outer, invDx, peakQ, peakT, tNow, phiCamera;
uniform float turbulence, skyGain, diskGain, tempScale;
uniform vec4 emitter;   // centre radius, rate, current phase relative to the camera, width
uniform vec2 backdrop;  // disc multiplier and Gaussian truncation radius
const float pi=3.14159265358979323846;
const float tau=2.*pi;
float pow4(float x){return x*x*x*x;}
mat2 rot(float a){float c=cos(a),s=sin(a);return mat2(c,s,-s,c);}
vec3 illuminant(float kelvin){
    return textureLod(planck,(clamp(kelvin,800.,20000.)-800.)*(1./19200.),0.).rgb;
}
#include "color.glsl"
vec3 photopic(float kelvin){
    if(kelvin<400.)return vec3(0.);
    float x=clamp(log2(kelvin/400.)/log2(1.e10/400.),0.,1.);
    return max(textureLod(visibleLut,(x*8191.+.5)/8192.,0.).rgb,vec3(0.));
}
vec2 galaxy(vec3 d){
    // Galactic north is not aligned with the spin axis. At infinity KS
    // azimuth is ordinary Cartesian azimuth. Unwrap across the seam.
    d.xy=rot(phiCamera-2.78)*d.xy;
    d.yz=rot(-.49)*d.yz;
    d.xz=rot(.28)*d.xz;
    return vec2(.5-atan(d.y,d.x)/tau,.5-asin(clamp(d.z,-1.,1.))/pi);
}
vec3 skyLight(vec3 d,float g,vec4 hx,vec4 hy){
    vec2 st=galaxy(d);
    vec2 dx=hx.w<0.?galaxy(hx.xyz)-st:vec2(.00075,0.);
    vec2 dy=hy.w<0.?galaxy(hy.xyz)-st:vec2(0.,.00075);
    dx.x-=round(dx.x);dy.x-=round(dy.x);
    vec3 stars=textureGrad(skymap,st,dx,dy).rgb;
    if(layer==5)return min(stars*skyGain*photopic(6100.*g)/photopic(6100.),vec3(2000.));
    stars*=vec3(.83,.94,1.22);
    // The atlas is broadband RGB. Approximate stellar colour change by
    // the B_nu shift of a representative photosphere, conserving g^4.
    vec3 tint=illuminant(6100.*g)/illuminant(6100.);
    return min(stars*tint*skyGain*pow4(min(12.,g)),vec3(2000.));
}
vec2 grad(vec2 x){
    x.x-=round(x.x);
    return x;
}
float structure(float r,float phi,float t,vec4 h0,vec4 hx,vec4 hy){
    // Short-lived patches have differentially rotating, geodesic centres.
    // Blend independent realizations over finite lifetimes to bound shear.
    float omega=1./(r*sqrt(r)+spin);
    float lifetime=104.;
    float epoch=t/lifetime;
    float w=fract(epoch);
    float l=log(r/inner);
    float angle=(phi+1.67*l)/tau+epochOffset;
    vec2 u=vec2(angle-omega*(lifetime*w)/tau+.381966*floor(epoch),l*.378);
    vec2 v=vec2(angle-omega*(lifetime*(w-1.))/tau+.381966*(floor(epoch)+1.),l*.378);
    // At source boundaries an implicit screen derivative may include
    // a sky direction in place of a radius. Explicit neighboring rays
    // avoid undefined logarithms and preserve the unwrapped phase.
    float order=round(h0.y/8.);
    if(hx.w<=0.||hy.w<=0.||round(hx.y/8.)!=order||round(hy.y/8.)!=order)
        return 1.;
    vec2 rr=vec2(hx.x,hy.x);
    vec2 dl=log(rr/r);
    vec2 da=(vec2(hx.y,hy.y)-h0.y+1.67*dl)/tau;
    vec2 x=grad(vec2(da.x,dl.x*.378));
    vec2 y=grad(vec2(da.y,dl.y*.378));
    vec2 du=(1./(rr*sqrt(rr)+spin)-omega)*lifetime/tau;
    vec2 dt=(h0.z-vec2(hx.z,hy.z))*omega/tau;
    vec2 xu=x-vec2(du.x*w+dt.x,0),yu=y-vec2(du.y*w+dt.y,0);
    vec2 xv=xu+vec2(du.x,0),yv=yu+vec2(du.y,0);
    vec2 f=textureGrad(flow,u,xu,yu).rg;
    vec2 h=textureGrad(flow,v,xv,yv).rg;
    vec2 detail=vec2(9.,2.3);
    vec2 a1=textureGrad(flow,u*detail+.184,xu*detail,yu*detail).rg;
    vec2 a2=textureGrad(flow,v*detail+.184,xv*detail,yv*detail).rg;
    f=f*.76+a1.yx*.68;
    h=h*.76+a2.yx*.68;
    float a=mod(floor(epoch),2.);
    float fade=smoothstep(0.,1.,w)*pi*.5;
    float b=mix(f.r,f.g,a)*cos(fade)+mix(h.g,h.r,a)*sin(fade);
    float sigma=.82*turbulence;
    return exp(sigma*b-.5*sigma*sigma);
}
vec4 endpoint(ivec2 pixel){
#ifdef CUDA_MAP
    return texelFetch(transfer,pixel.y*width+pixel.x);
#else
    return texelFetch(transfer,pixel,0);
#endif
}
vec3 radiance(vec4 h,vec4 hx,vec4 hy){
    if(h.w<0.){
        vec3 s=skyLight(h.xyz,-h.w,hx,hy);
        return layer==0||layer==5?s:s*.16;
    }
    if(!(h.w>0.))return vec3(0.);
    float r=h.x,order=round(h.y/8.),phi=h.y-order*8.+phiCamera,g=h.w;
    if(layer==1)return shifted(g);
    if(layer==3)return orderColor(order);
    if(layer==4)return heat(clamp(h.z/100.,0.,1.));
    float x=(sqrt(r)-sqrt(inner))*invDx;
    float q=textureLod(flux,(x+.5)/4096.,0.).r;
    if(layer==2)return heat(clamp(sqrt(sqrt(q/peakQ)),0.,1.));
    float t=tNow-h.z;
    float modulator=turbulence>0.?structure(r,phi,t,h,hx,hy):1.;
    float edge=smoothstep(0.,.38,1.-r/outer);
    float emitted=max(q/peakQ*modulator*edge,0.);
    if(emitter.x>0.){
        // A local, orbiting excess in the source frame. Sample the phase
        // at actual emission time separately along every lensed path.
        float delta=h.y-order*8.+emitter.y*h.z-emitter.z;
        vec2 u=vec2(r/emitter.x-1.,delta-tau*round(delta/tau))/emitter.w;
        float excess=max(abs(u.x),abs(u.y))<=backdrop.y?exp(-.5*dot(u,u)):0.;
        emitted=emitted*backdrop.x+6.*excess;
    }
    float observed=emitted*pow4(min(g,16.));
    float kelvin=peakT*sqrt(sqrt(emitted));
    // A shifted Planck spectrum is exactly another Planck spectrum at
    // temperature g*T. Its normalization already includes the shift.
    if(layer==5)return min(photopic(kelvin*g)*visibleGain,vec3(2000.));
    // Hue represents redshifted T on a scaled temperature axis. The
    // luminosity is bolometric; the UV/X-ray peak is outside human vision.
    return illuminant(kelvin*g*tempScale)*min(diskGain*observed,2000.);
}

#ifdef UMBRA_REFINE
#ifdef CUDA_MAP
void main(){
    ivec2 p=ivec2(gl_FragCoord.xy);
    int index=p.y*width+p.x;
    int code=int(texelFetch(transfer,mapBase+(index>>2))[index&3])-1;
    if(code<0)discard;
    int count=4<<(2*(code&3));
    int start=mapBase+((mapBase+3)>>2)+(code>>2)*count;
    vec3 sum=vec3(0.);
    for(int k=0;k<count;k++){
        sum+=radiance(texelFetch(transfer,start+k),texelFetch(transfer,start+(k^1)),
                       texelFetch(transfer,start+(k^2)));
    }
    hdr=sum/float(count);
}
#else
bool discontinuity(vec4 a,vec4 b){
    if(sign(a.w)!=sign(b.w))return true;
    if(a.w<0.)return dot(a.xyz,b.xyz)<.999;
    if(a.w==0.)return false;
    if(round(a.y/8.)!=round(b.y/8.))return true;
    float angle=abs(a.y-b.y);
    return abs(a.x-b.x)>.036*min(a.x,b.x)||min(angle,tau-angle)>.058;
}
void main(){
    ivec2 p=ivec2(gl_FragCoord.xy),limit=ivec2(uResolution)-1;
    vec4 c=endpoint(p);
    if(!(c.w>0.&&round(c.y/8.)>=2.)&&
       !discontinuity(c,endpoint(max(p-ivec2(1,0),ivec2(0))))&&
       !discontinuity(c,endpoint(min(p+ivec2(1,0),limit)))&&
       !discontinuity(c,endpoint(max(p-ivec2(0,1),ivec2(0))))&&
       !discontinuity(c,endpoint(min(p+ivec2(0,1),limit))))discard;
    // Stratify only where neighboring geodesics diverge rapidly or
    // terminate on different surfaces. Average linear radiances before
    // applying any optical spread or display response.
    vec3 sum=vec3(0.);
    float ds=.5/float(subdivisions);
    for(int j=0;j<subdivisions;j++)for(int i=0;i<subdivisions;i++){
        vec2 base=vec2(p)+(vec2(i,j)*2.+.5)*ds;
        vec4 bundle[4];
        for(int k=0;k<4;++k)
            bundle[k]=tracePixel(base+ds*vec2(k&1,k>>1));
        for(int k=0;k<4;++k)
            sum+=radiance(bundle[k],bundle[k^1],bundle[k^2]);
    }
    hdr=sum*(ds*ds);
}
#endif
#else
void main(){
    ivec2 p=ivec2(gl_FragCoord.xy);
    vec4 h=endpoint(p);
    vec4 hx=endpoint(ivec2(min(p.x^1,width-1),p.y));
    vec4 hy=endpoint(ivec2(p.x,min(p.y^1,height-1)));
    hdr=radiance(h,hx,hy);
}
#endif
