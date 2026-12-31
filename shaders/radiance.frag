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
#ifdef UMBRA_SURFACE
uniform sampler2D fine;
uniform int taps;
#endif
uniform sampler2D flow;
uniform sampler1D flux;
uniform sampler1D planck;
uniform sampler1D visibleLut;
uniform float visibleGain;
uniform int width, height, layer;
uniform float epochOffset;
uniform vec2 exposureWindow; // duration in M, camera azimuth rate
uniform float spin, inner, outer, invDx, peakQ, peakT, tNow, phiCamera;
uniform float turbulence, skyGain, diskGain, tempScale, paletteK;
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
#include "sky.glsl"
// Match the angular covariance of source-plane advection during an
// exposure. Stretch the gradient perpendicular to d(log r) so neither
// its radial variance nor the radial-angular covariance is changed.
vec2 expose(vec2 da,vec2 normal,float delta){
    float a=dot(da,normal);
    float spread=sqrt(a*a+delta*delta);
    return da+normal*((a<0.?-spread:spread)-a);
}
float structure(float r,float phi,float t,vec4 h0,vec4 hx,vec4 hy){
    // A neighboring geodesic can terminate on another image or on the sky.
    float order=round(h0.y/8.);
    if(hx.w<=0.||hy.w<=0.||round(hx.y/8.)!=order||round(hy.y/8.)!=order)
        return 1.;
    float l=log(r/inner);
    vec2 rr=vec2(hx.x,hy.x);
    vec2 dl=log(rr/r);
    float omega=1./(r*sqrt(r)+spin);
    vec2 neighborOmega=1./(rr*sqrt(rr)+spin);
    vec2 dphi=vec2(hx.y,hy.y)-h0.y;
    dphi-=tau*round(dphi/tau);
    vec2 dtime=h0.z-vec2(hx.z,hy.z);
    float speedBlur=(omega-exposureWindow.y)*exposureWindow.x/tau;
    vec2 normal=dot(dl,dl)>1.e-20?normalize(vec2(dl.y,-dl.x)):vec2(1.,0.);
    vec2 field=vec2(0.);
    // Large sheared eddies and faster-changing patches of dissipation.
    // Give the latter more weight where the orbital time is shortest.
    float small=.48+.22*smoothstep(.010,.038,omega);
    for(int i=0;i<2;++i){
        float pitch=i==0?.54:-.27;
        float speed=i==0?2.:8.;
        float scale=i==0?.55:.86;
        // Integral repeat counts preserve each annulus's precomputed
        // mean. The smaller scale alternates two coprime harmonics.
        float life=104./speed;
        float epoch=t/life;
        float w=fract(epoch);
        float age=w*life;
        float a=mod(floor(epoch)+float(i),2.);
        float first=i==0?1.:11.+2.*a;
        float next=i==0?1.:13.-2.*a;
        float turn=epochOffset*speed+.381966*floor(epoch);
        float base=(phi+pitch*l-omega*age)/tau;
        vec2 u=vec2(base*first+turn,l*scale+float(i)*.39);
        vec2 v=vec2((base+omega*life/tau)*next+turn+.381966,u.y);
        // Differentiate the retarded material angle at both emission
        // events. The two bands follow the same local gas angular rate.
        vec2 shear=neighborOmega-omega;
        vec2 da=(dphi+pitch*dl-neighborOmega*dtime-shear*age)/tau;
        vec2 du=da*first,dv=(da+life*shear/tau)*next;
        // Compress the short-lived features along an advected angular
        // wave. The derivative is positive everywhere. Applying it to
        // the emissivity as well as its footprint preserves total
        // annular flux under this change of material coordinates.
        vec2 jac=vec2(1.);
        if(i==1){
            vec2 phase=tau*(3.*vec2(base,base+omega*life/tau)+turn+vec2(0.,.381966))+3.4*l;
            vec2 amp=.28*cos(phase);
            vec2 bend=(.28/(3.*tau))*sin(phase);
            jac+=amp;
            u.x+=first*bend.x;
            v.x+=next*bend.y;
            du=du*jac.x+first*amp.x*(3.4/(3.*tau))*dl;
            dv=dv*jac.y+next*amp.y*(3.4/(3.*tau))*dl;
        }
        if(exposureWindow.x>0.){
            du=expose(du,normal,speedBlur*first*jac.x);
            dv=expose(dv,normal,speedBlur*next*jac.y);
        }
        vec4 f=textureGrad(flow,u,vec2(du.x,dl.x*scale),vec2(du.y,dl.y*scale));
        vec4 h=textureGrad(flow,v,vec2(dv.x,dl.x*scale),vec2(dv.y,dl.y*scale));
        vec2 start=jac.x*mix(f.rb,f.ga,a);
        vec2 finish=jac.y*mix(h.ga,h.rb,a);
        field+=(i==0?1.-small:small)*mix(start,finish,smoothstep(0.,1.,w));
    }
    return mix(mix(1.,field.x,min(1.,turbulence)),field.y,max(0.,turbulence-1.));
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
    float edge=smoothstep(0.,0.23,1.-r/outer);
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
    return illuminant(paletteK*pow(max(.01,kelvin*g*tempScale),1.42))*min(diskGain*observed,2000.);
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
    vec4 hx=endpoint(ivec2((p.x^1)<width?(p.x^1):max(p.x-1,0),p.y));
    vec4 hy=endpoint(ivec2(p.x,(p.y^1)<height?(p.y^1):max(p.y-1,0)));
#ifdef UMBRA_SURFACE
    if(h.w>0.){
        // Reevaluate spectral and material radiance at each emission event.
        // Use the native angular footprint for distant starlight. Separate
        // sparse quadrature still resolves caustics and silhouettes.
        vec4 a=texelFetch(fine,2*p,0),b=texelFetch(fine,2*p+ivec2(1,0),0);
        vec4 c=texelFetch(fine,2*p+ivec2(0,1),0),d=texelFetch(fine,2*p+1,0);
        // Under load, alternate the retained diagonal. Swapping the
        // data first keeps all lanes on a single shading branch.
        if(taps==2&&((p.x^p.y)&1)!=0){
            vec4 t=a;a=b;b=t;t=c;c=d;d=t;
        }
        vec3 sum=radiance(a,b,c)+radiance(d,c,b);
        if(taps==4)sum+=radiance(b,a,d)+radiance(c,d,a);
        hdr=sum/float(taps);
        return;
    }
#endif
    hdr=radiance(h,hx,hy);
}
#endif
