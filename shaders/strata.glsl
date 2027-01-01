// Ordered grey absorption and emission on Kerr null rays in Explore.
// This file shares the geodesic solver's Mino parameter and KS charts.
uniform sampler3D clouds;
uniform sampler1D flux,planck;
uniform sampler2D skymap;
#include "material.glsl"
#include "sky.glsl"
uniform vec4 atmosphere; // pressure factor, flared H/r, optical depths of gas and midplane
uniform vec4 gasSource;  // inverse flux spacing, inverse peak, intensity scale, thermal palette
uniform vec3 ambient;    // corona gain, sky gain, corona temperature
#include "thermal.glsl"
const float turns=.15915494309;
vec3 emittedGas=vec3(0.);
float trans=1.,firstLayer=0.,otherLayers=0.;
bool crossedSheet=false;
float deflection=0.;
#ifdef UMBRA_RESOLVE
uniform sampler2D gasLight;
uniform int samplesPerPixel;
#endif
vec3 blackbody(float k){
    return textureLod(planck,clamp((k-800.)/19200.,0.,1.),0.).rgb;
}
float windowGas(float u){
    return smoothstep(0.,.48,1.-1./(uDisk.y*u))*smoothstep(0.,.18,1.-uDisk.x*u);
}
float heating(float u){
    float r=1./u;
    float x=(sqrt(r)-sqrt(uDisk.x))*gasSource.x;
    return textureLod(flux,(x+.5)/4096.,0.).r*gasSource.y*heatingWindow(1.-r/uDisk.y);
}
float shiftGas(System f,float u,float z){
    float u32=u*sqrt(u),p=f.a*u32,aa=f.aa*u*u,z2=z*z;
    float den=1.-3.*u+2.*p+u*z2*(1.+aa-2.*(2.*p-aa+p*p*z2)/(1.+aa*z2));
    return sqrt(max(den,0.))/max(1.e-10,f.E*(1.+p)-f.L*u32);
}
vec3 thermalGas(float heat,float g){
    float q=heat*(g*g)*(g*g);
#ifdef UMBRA_TEST
    return vec3(q);
#else
    return thermalPalette(gasSource.w*pow(max(q,1.e-8),.355))*min(2000.,gasSource.z*q);
#endif
}
// Physical azimuth and retarded Kerr-Schild time of this emission.
vec2 eventGas(vec4 pos,vec2 A,float side){
    float radius=1./pos.x;
    if(side>0.){
        vec2 diff=chartShift(radius,spin);
        A+=vec2(diff.x,-radius-diff.y);
    }else A.y+=radius;
    return vec2(A.x+phiCamera+atan(pos.z,pos.y),tNow-A.y);
}
vec2 gasTexture(vec4 pos,vec2 event){
    float u=pos.x,radius=1./u;
    float omega=u*sqrt(u)/(1.+spin*u*sqrt(u));
    float angle=event.x;
    // A parcel already carries 29 M of differential winding at the
    // start of an epoch. A second, younger field replaces it smoothly.
    float t=event.y+22.;
    float epoch=floor(t/26.0);
    float w=t/26.0-epoch,age=w*26.0;
    float logR=log(radius/uDisk.x);
    float start=(angle+0.48*logR-omega*(age+29.0))*turns+4.0*epochOffset+epoch*.381966;
    vec2 ph=vec2(start,start+.381966+26.0*omega*turns);
    vec2 swing=6.2831853*ph+0.74*logR;
    vec2 pX=8.0*ph;
    vec2 v=logR*1.36+0.04815*cos(3.*swing);
    vec2 z=pos.w*4.8+.417+0.13551*sin(5.*swing);
    // Filter across the angular displacement during one exposure.
    float footprint=8.0*float(textureSize(clouds,0).x)*turns*abs(omega-exposureWindow.y)*exposureWindow.x;
    float lod=log2(max(1.,footprint));
    vec4 a=textureLod(clouds,vec3(pX.x,v.x,z.x),lod);
    vec4 b=textureLod(clouds,vec3(pX.y,v.y,z.y),lod);
    float blend=smoothstep(0.,1.,w);
    vec4 d=mix(a,b,blend);
    d.xyz=.5+(d.xyz-.5)*inversesqrt(1.-2.*blend*(1.-blend));
    vec3 f=(d.xyz-.5)*3.84615;
    float contrast=turbulence*.91;
    // Density and energy dissipation are correlated but distinct.
    float rho=exp(contrast*(1.39*f.x+.46*f.z+0.46*(d.w-.23))-0.59*contrast*contrast);
    float power=exp(contrast*(0.82*f.y+.52*f.z+1.85*(d.w-.23))-0.375*contrast*contrast);
    // Finite intermittency. The outer flow permits stronger fluctuations
    // than the hotter, steadier inner region, as in the dense layer.
    float scale=mix(5.,25.,smoothstep(.3,1.25,logR));
    return vec2(25.*rho/(24.+rho),(scale+1.)*power/(scale+power));
}
float absorptance(float tau){
    return tau<.003?tau*(1.-.5*tau):1.-exp(-tau);
}
void layerGas(System f,vec4 point,vec2 A,float side,float Q){
    float u=point.x;
    if(u*uDisk.x>1.||u*uDisk.y<1.)return;
    float g=shiftGas(f,u,0.);
    float cosine=max(.0001,sqrt(max(0.,Q))*g*u);
    vec2 parcel=eventGas(point,A,side);
    float density=turbulence>0.?gasTexture(point,parcel).x:1.;
    float weight=trans*absorptance(atmosphere.w*windowGas(u)*density/cosine);
    bool separate=!crossedSheet;
#ifdef UMBRA_RESOLVE
    // At a subpixel boundary, multiply each incident intensity by its
    // own transmission before averaging. A ray can miss the sheet even
    // when one of its immediate neighbours lands on it.
    separate=separate&&samplesPerPixel==1;
#endif
    if(separate){
        // Keep the first sheet's detailed emission on the native ray grid.
        firstLayer=weight;
    }else{
#ifdef UMBRA_TEST
        otherLayers+=weight*thermalGas(heating(u),g).r;
#else
        // Later crossings have no adjacent bundle on the same sheet.
        // Approximate an isotropic source footprint from the pixel cone.
        float width=clamp(2.*uCamera.x*u*uLens.y/uResolution.y,.0004,.2);
        float r=1./u;
        vec4 center=vec4(r,0.,0.,1.);
        vec4 radial=vec4(r*(1.+width),0.,0.,1.);
        vec4 angular=vec4(r,width,0.,1.);
        float light=turbulence>0.?structure(r,parcel.x,parcel.y,center,radial,angular):1.;
        emittedGas+=weight*thermalGas(heating(u)*light,g);
#endif
    }
    crossedSheet=true;
    trans-=weight;
}
void coronaSegment(System f,float u,float z,float horizon,float dl){
#ifndef UMBRA_TEST
    if(ambient.x>0.){
        vec2 pair=emission(u,z,horizon,f);
        float shift=pair.y/max(1.e-14,pair.x);
        emittedGas+=trans*ambient.x*pair.x*dl*blackbody(ambient.z*shift);
    }
#endif
}
float volumeGas(System f,vec4 point,vec4 materialPoint,vec2 A,float side,float dl){
    float u=point.x,z=point.w;
    float lost=0.,tau=0.;
    if(u*uDisk.x<1.&&u*uDisk.y>1.){
        float h=atmosphere.y+atmosphere.x*u*(1.-sqrt(uDisk.x*u));
        float y=z/h;
        if(abs(y)<5.){
            float g=shiftGas(f,u,z);
            vec2 field=turbulence>0.?gasTexture(materialPoint,eventGas(materialPoint,A,side)):vec2(1.);
            float column=atmosphere.z*windowGas(u)*.39894228*exp(-.5*y*y)*field.x;
            // dτ = κ Σ dλ_M/g. κ has units M^-1. h is the ratio H/r.
            tau=column*(1.+f.aa*z*z*u*u)*dl/(max(1.e-10,g)*u*h);
            lost=absorptance(tau);
            emittedGas+=trans*lost*thermalGas(heating(u)*field.y,g);
        }
    }
    // Mean transmission over the segment for uniformly mixed emissivity.
    float weight=trans*(tau>.003?lost/tau:1.-.5*tau);
    trans*=1.-lost;
    return weight;
}
void gasInterval(System f,vec4 q,vec4 e,vec4 v,vec4 ve,vec2 A,vec2 da,vec2 dm,vec2 de,
                 float h,float side,float horizon,float lo,float hi){
    if(hi<=lo)return;
    // Bound the entire cubic, including radial and polar turning points,
    // with the convex hull of its Bezier control vertices. Across every
    // radius the maximum pressure height is at r = 9 r_in / 4.
    vec2 a=q.xw+(h/3.)*v.xw,b=e.xw-(h/3.)*ve.xw;
    vec2 low=min(min(q.xw,e.xw),min(a,b)),high=max(max(q.xw,e.xw),max(a,b));
    float limit=5.*(atmosphere.y+atmosphere.x*(4./27.)/uDisk.x);
    if(low.x*uDisk.x>=1.||low.y>limit||high.y< -limit){
        vec4 m=hermite(q,e,h*v,h*ve,.5*(lo+hi));
        coronaSegment(f,m.x,m.w,horizon,h*(hi-lo));
        return;
    }
    float end=hi;
    vec2 moment=vec2(0.);
    // Clip to the global 5H envelope first. Even a very thin layer
    // then receives a full set of samples on either side of the sheet.
    if(abs(q.w)>limit&&q.w*e.w<limit*abs(q.w)){
        float z=sign(q.w)*limit;
        float cut=clamp(crossing(q.w-z,e.w-z,h*v.w,h*ve.w),lo,hi);
        moment=trans*(cut-lo)*vec2(1.,.5*(lo+cut));
        lo=cut;
    }
    if(abs(e.w)>limit&&q.w*e.w<limit*abs(e.w)){
        float z=sign(e.w)*limit;
        hi=clamp(crossing(q.w-z,e.w-z,h*v.w,h*ve.w),lo,hi);
    }
    float u=max(1./uDisk.y,min(q.x,e.x));
    float ht=atmosphere.y+atmosphere.x*u*max(0.,1.-sqrt(uDisk.x*u));
    // Estimate the change in the material angle phi - Omega (t-delay)
    // from the midpoint KS rates and the same chart corrections as the
    // emitter. This affects only how many samples we take on the cubic.
    float um=max(.5*(q.x+e.x),1./uDisk.y);
    float z=.5*(q.w+e.w);
    float delta=max(.02,1.-2.*um+f.aa*um*um);
    float dlnr=(q.x-e.x)/um;
    float omega=um*sqrt(um)/(1.+f.a*um*sqrt(um));
    float dPhi=(q.y*e.z-q.z*e.y)/max(.6,1.-z*z)+h*dm.x;
    float dtime=h*dm.y;
    if(side>0.){
        dPhi+=dlnr*2.*f.a*um/delta;
        dtime-=dlnr*(1./um+4./delta);
    }else dtime+=dlnr/um;
    float winding=.48+1.5*omega*(1.-f.a*omega)*29.;
    float advection=dPhi+winding*dlnr+omega*dtime;
    float span=max(.71*abs(advection),1.12*abs(dlnr));
    float density=max(span,abs(q.w-e.w)*max(1.4,.088/max(1.e-9,ht)));
    float stride=uDisk.z<.07?.03125:.245;
    // Clip the final panel instead of moving every midpoint when
    // the number of intervals changes under a small camera motion.
    float panels=clamp((hi-lo)*density/(stride*uDisk.z),1.,uDisk.z<.07?384.:64.);
    float ds=(hi-lo)/panels;
    // Adjacent rays stagger the sample of the advected fluctuations.
    // Keep the smooth source, opacity envelope and metric at midpoint.
    int ix=int(gl_FragCoord.x),iy=int(gl_FragCoord.y);
    float phase=float(((ix^iy)&1)*2+(iy&1))*.25-.375;
    if(uDisk.z<.12)phase=0.;
    for(int k=0;k<int(ceil(panels));k++){
        float left=lo+float(k)*ds;
        float width=min(ds,max(0.,hi-left));
        float t=left+.5*width;
        vec4 at=hermite(q,e,h*v,h*ve,t);
        float middle=t+width*phase;
        vec4 loc=hermite(q,e,h*v,h*ve,middle);
        vec2 B=A+integrate(da,dm,de,h,middle);
        float transmission=volumeGas(f,at,loc,B,side,h*width);
        moment+=transmission*width*vec2(1.,t);
#ifndef UMBRA_TEST
        if(trans<.0004)break;
#endif
    }
    moment+=trans*(end-hi)*vec2(1.,.5*(hi+end));
    // The broader corona varies slowly relative to the gas. Evaluate
    // its emissivity at the transmission-weighted mean point on this
    // interval. This integrates constant and linear sources exactly
    // with respect to the panel weights.
#ifndef UMBRA_TEST
    if(ambient.x>0.&&moment.x>0.){
        vec4 m=hermite(q,e,h*v,h*ve,moment.y/moment.x);
        vec2 pair=emission(m.x,m.w,horizon,f);
        float shift=pair.y/max(1.e-14,pair.x);
        emittedGas+=ambient.x*pair.x*h*moment.x*blackbody(ambient.z*shift);
    }
#endif
}
vec3 coveredSky(vec4 end,vec4 hx,vec4 hy){
    vec3 stars=skyImage(end.xyz,hx,hy,phiCamera,uResolution.y);
    float g=min(12.,-end.w);
    vec3 tint=blackbody(6100.*g)/blackbody(6100.);
    return min(stars*vec3(.83,.94,1.22)*ambient.y*tint*g*g*g*g,vec3(2000.));
}
vec4 resolveGas(vec4 endpoint){
#ifdef UMBRA_TEST
    return vec4(emittedGas.r,firstLayer,otherLayers,trans);
#else
    // If the primary ray ended on the midplane, the continuation
    // supplies the light behind it. Other sky rays keep the native PSF.
#ifdef UMBRA_RESOLVE
    // Sparse edge subrays lack neighbours in the same image order.
    vec4 hx=vec4(0.),hy=vec4(0.);
#else
    // Differentiate at uniform control flow before selecting the rays
    // reaching the sky. Use the same pairs of neighbours as the primary
    // detector so a transparent path preserves the stellar footprint.
    vec4 hx=endpoint+(mod(gl_FragCoord.x,2.)<1.?1.:-1.)*dFdx(endpoint);
    vec4 hy=endpoint+(mod(gl_FragCoord.y,2.)<1.?1.:-1.)*dFdy(endpoint);
#endif
    bool includeSky=crossedSheet;
#ifdef UMBRA_RESOLVE
    if(samplesPerPixel>1){
        includeSky=true;
        crossedSheet=true; // firstLayer stays zero for an independently resolved ray
    }
#endif
    if(includeSky&&trans>.0004&&endpoint.w<0.)emittedGas+=trans*coveredSky(endpoint,hx,hy);
    return vec4(min(emittedGas,vec3(24000.)),crossedSheet?firstLayer:trans);
#endif
}
