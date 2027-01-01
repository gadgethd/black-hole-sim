// Both the direct image and rays that reach the midplane more than
// once must sample the same retarded source at the same event.
uniform sampler2D flow;
uniform float spin,inner,tNow,phiCamera,turbulence,epochOffset;
uniform vec2 exposureWindow; // duration in M, camera azimuth rate
const float tau=6.28318530717958647692;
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
    // The hot inner region has a steadier component. Broad structures
    // give way to more intermittent heating further out. Both mixtures
    // depend only on radius, preserving mean flux at each annulus.
    float activity=smoothstep(.28,1.38,l);
    float small=.60+.21*activity;
    for(int i=0;i<2;++i){
        float pitch=i==0?.32:.14;
        float speed=i==0?2.:8.;
        float scale=i==0?.46:.60;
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
    field=mix(vec2(1.),field,.32+.68*activity);
    return mix(mix(1.,field.x,min(1.,turbulence)),field.y,max(0.,turbulence-1.));
}
