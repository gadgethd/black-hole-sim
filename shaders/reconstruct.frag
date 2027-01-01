#version 410 core
layout(location=0) in vec2 uv;
layout(location=0) out vec4 radiance;
uniform sampler2D gasLight;
#ifdef CUDA_MAP
uniform samplerBuffer transfer;
#else
uniform sampler2D transfer;
#endif
uniform vec3 uFront, uRight, uUp;
uniform vec2 uResolution;
uniform vec4 uLens,uCamera,uBasis,uRates;
vec4 endpoint(ivec2 p){
#ifdef CUDA_MAP
    return texelFetch(transfer,p.y*int(uResolution.x)+p.x);
#else
    return texelFetch(transfer,p,0);
#endif
}
vec4 readGas(vec2 offset,vec4 center){
    vec2 t=uv+offset/vec2(textureSize(gasLight,0));
    vec4 flags=textureGather(gasLight,t,3);
    if(any(lessThan(flags,vec4(-1.1)))||any(lessThan(flags*sign(center.a),vec4(0.))))return center;
    vec4 tap=textureLod(gasLight,t,0.);
    if(center.a==0.)tap.a=0.;
    return tap;
}
void main(){
    ivec2 p=min(ivec2(uv*uResolution),ivec2(uResolution)-1);
    vec4 ray=endpoint(p);
    vec4 origin=texelFetch(gasLight,ivec2(gl_FragCoord.xy),0);
    // Average all four staggered phases on the live grid, retaining the
    // sign of the boundary term. A -2 tag always requests new rays.
    vec4 box=origin;
    if(origin.a>=-1.01){
        box=.25*(readGas(vec2(.5,.5),origin)+readGas(vec2(-.5,-.5),origin)+
                  readGas(vec2(.5,-.5),origin)+readGas(vec2(-.5,.5),origin));
    }
    float spin=uCamera.y;
    float r=max(ray.x,.1);
    float omega=1./max(r*sqrt(r)+spin,.01);
    // Direction tangent to the mean phase of a sheared parcel. Use the
    // time delay and the gradients of the physical emitter coordinates.
    vec2 dl=vec2(dFdx(r),dFdy(r))/r;
    vec2 da=vec2(dFdx(ray.y),dFdy(ray.y));
    vec2 dt=vec2(dFdx(ray.z),dFdy(ray.z));
    da-=6.2831853*round(da/6.2831853);
    vec2 phase=da+(.48+63.*omega*(1.-spin*omega))*dl+omega*dt;
    float magnitude=length(phase);
    float orderChange=fwidth(ray.w>0.?round(ray.y/8.):-1.);
    if(origin.a>0.||origin.a< -1.01||ray.w<=0.||orderChange>0.||magnitude<.002||magnitude>.8){
        radiance=box;
        return;
    }
    vec2 tangent=vec2(phase.y,-phase.x)/magnitude;
    // Estimate the angle to the normal at this equatorial crossing
    // from the polar potential. Only use the directional filter for
    // steep rays traversing a short depth through the atmosphere.
    vec2 xy=((2.*(vec2(p)+.5)/uResolution-1.)*vec2(uLens.x,1.)+uLens.zw)*uLens.y;
    vec3 d=normalize(uFront+xy.x*uRight+xy.y*uUp);
    float m=uBasis.x*d.y,b=-uBasis.y*d.z;
    float aE=spin*(uRates.x+uRates.y*d.x+uBasis.z*uCamera.z*b);
    float Q=m*m+uCamera.w*uCamera.w*(b*b-aE*aE);
    float mu=ray.w*sqrt(max(Q,0.))/r;
    float span=smoothstep(.002,.011,magnitude)*smoothstep(.24,.51,mu);
    if(span<.02){radiance=box;return;}
    vec2 dir=tangent*span;
    vec4 total=box*.20;
    total+=.24*(readGas(1.4*dir,origin)+readGas(-1.4*dir,origin));
    total+=.16*(readGas(3.5*dir,origin)+readGas(-3.5*dir,origin));
    radiance=mix(box,total,span);
}
