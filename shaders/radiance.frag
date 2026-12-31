#version 410 core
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
uniform int width, layer;
uniform float spin, inner, outer, invDx, peakQ, peakT, tNow, phiCamera;
uniform float turbulence, skyGain, diskGain, tempScale;
const float pi=3.14159265358979323846;
const float tau=2.*pi;
float pow4(float x){return x*x*x*x;}
mat2 rot(float a){float c=cos(a),s=sin(a);return mat2(c,s,-s,c);}
vec3 illuminant(float kelvin){
    return textureLod(planck,(clamp(kelvin,800.,20000.)-800.)*(1./19200.),0.).rgb;
}
vec3 heat(float t){
    vec3 a=mix(vec3(.012,.003,.065),vec3(.34,.032,.33),smoothstep(.0,.4,t));
    a=mix(a,vec3(1.0,.18,.047),smoothstep(.3,.75,t));
    return mix(a,vec3(2.3,1.95,.82),smoothstep(.68,1.,t));
}
vec3 shifted(float g){
    vec3 mid=vec3(.64,.64,.59);
    if(g<1.)return mix(vec3(.82,.045,.012),mid,smoothstep(.37,1.,g));
    return mix(mid,vec3(.014,.31,1.56),smoothstep(1.,1.48,g));
}
vec3 skyLight(vec3 d,float g){
    // Galactic north is not aligned with the spin axis. At infinity KS
    // azimuth is ordinary Cartesian azimuth. Unwrap across the seam.
    d.xy=rot(phiCamera-2.78)*d.xy;
    d.yz=rot(-.49)*d.yz;
    d.xz=rot(.28)*d.xz;
    vec2 st=vec2(.5-atan(d.y,d.x)/tau,.5-asin(clamp(d.z,-1.,1.))/pi);
    vec2 dx=dFdx(st),dy=dFdy(st);
    dx.x-=round(dx.x);dy.x-=round(dy.x);
    vec3 stars=textureGrad(skymap,st,dx,dy).rgb*vec3(.83,.94,1.22);
    // The atlas is broadband RGB. Approximate stellar colour change by
    // the B_nu shift of a representative photosphere, conserving g^4.
    vec3 tint=illuminant(6100.*g)/illuminant(6100.);
    return min(stars*tint*skyGain*pow4(min(12.,g)),vec3(2000.));
}
vec2 grad(vec2 x){
    x.x-=round(x.x);
    return x;
}
float structure(float r,float phi,float t){
    // Short-lived patches have differentially rotating, geodesic centres.
    // Blend independent realizations over finite lifetimes to bound shear.
    float omega=1./(r*sqrt(r)+spin);
    float lifetime=104.;
    float epoch=t/lifetime;
    float w=fract(epoch);
    float l=log(r/inner);
    float angle=(phi+1.67*l)/tau;
    vec2 u=vec2(angle-omega*(lifetime*w)/tau+.381966*floor(epoch),l*.378);
    vec2 v=vec2(angle-omega*(lifetime*(w-1.))/tau+.381966*(floor(epoch)+1.),l*.378);
    // Compute an unwrapped differential. A plain dFdx(fract(epoch))
    // spuriously filters away whole rows at a cell boundary.
    vec2 x=grad(dFdx(vec2(angle,l*.378)));
    vec2 y=grad(dFdy(vec2(angle,l*.378)));
    vec2 du=vec2(dFdx(omega),dFdy(omega))*lifetime/tau;
    vec2 dt=vec2(dFdx(t),dFdy(t))*omega/tau;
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
void main(){
    ivec2 xy=ivec2(gl_FragCoord.xy);
#ifdef CUDA_MAP
    vec4 h=texelFetch(transfer,xy.y*width+xy.x);
#else
    vec4 h=texelFetch(transfer,xy,0);
#endif
    if(h.w<0.){
        vec3 s=skyLight(h.xyz,-h.w);
        hdr=layer==0?s:s*.16;
        return;
    }
    if(!(h.w>0.)){hdr=vec3(0.);return;}
    float r=h.x,order=round(h.y/8.),phi=h.y-order*8.+phiCamera,g=h.w;
    float x=(sqrt(r)-sqrt(inner))*invDx;
    float q=textureLod(flux,(x+.5)/4096.,0.).r;
    float t=tNow-h.z;
    float modulator=structure(r,phi,t);
    float edge=smoothstep(0.,.38,1.-r/outer);
    float emitted=max(q/peakQ*modulator*edge,0.);
    float observed=emitted*pow4(min(g,16.));
    float kelvin=peakT*sqrt(sqrt(emitted));
    // Hue represents redshifted T on a scaled temperature axis. The
    // luminosity is bolometric; the UV/X-ray peak is outside human vision.
    if(layer==0) hdr=illuminant(kelvin*g*tempScale*.88)*min(diskGain*observed,2000.);
    else if(layer==1) hdr=shifted(g);
    else if(layer==2) hdr=heat(clamp(sqrt(sqrt(q/peakQ)),0.,1.));
    else if(layer==3) hdr=order<.5?vec3(.056,.135,.18):order<1.5?vec3(.038,.91,.85):order<2.5?vec3(2.,.47,.019):vec3(3.,2.6,2.5);
    else hdr=heat(clamp(h.z/100.,0.,1.));
}
