#version 410 core
// These maps are evaluated once on an annulus in material coordinates.
// Lengths in (azimuth, log radius) are comparable for a local patch of gas.
// Wrapping the integer lattice makes all scales exactly periodic.
layout(location=0) in vec2 uv;
layout(location=0) out vec4 color;
vec2 hash(ivec2 ij) {
    uvec2 q = uvec2(ij.x)*uvec2(1597334677u,3812015801u)
            + uvec2(ij.y)*uvec2(2798796415u,747796405u);
    q ^= q >> 16; q *= 0x7feb352du; q ^= q >> 15; q *= 0x846ca68bu; q ^= q >> 16;
    return vec2(q)*(2./4294967296.)-1.;
}
vec2 n(vec2 p, ivec2 f){
    p*=vec2(f);
    ivec2 a=ivec2(floor(p)) & (f-1), b=(a+1)&(f-1);
    vec2 t=fract(p);
    t=t*t*t*(t*(t*6.-15.)+10.);
    return mix(mix(hash(a),hash(ivec2(b.x,a.y)),t.x),
               mix(hash(ivec2(a.x,b.y)),hash(b),t.x), t.y);
}
// Advect the atlas through a hierarchy of vortices. A Gaussian angular
// displacement around each independently oriented centre rolls up filaments.
// Area preserving for one vortex, confined to the periodic patch.
vec2 eddies(vec2 p,ivec2 cells,float strength){
    vec2 u=p*vec2(cells),origin=floor(u);
    vec2 d=fract(u)-.5,displacement=vec2(0.);
    for(int j=-1;j<=1;j++)for(int i=-1;i<=1;i++){
        ivec2 offset=ivec2(i,j);
        ivec2 id=(ivec2(origin)+offset)&(cells-1);
        vec2 seed=hash(id);
        vec2 x=d-vec2(offset)-.27*seed;
        float r2=dot(x,x);
        float a=strength*hash(id+ivec2(91,27)).x*exp(-r2*13.)*(1.-smoothstep(.26,.50,r2));
        float s=sin(a),c=cos(a);
        displacement+=mat2(c-1.,s,-s,c-1.)*x;
    }
    return p+displacement/vec2(cells);
}
void main(){
    // Wind separate broad and fine components in the same material frame.
    // Use fewer folds for the heating envelope so that even broad mips
    // retain distinct cloud complexes with intervals of cooler emission.
    vec2 p=uv, q=p+vec2(.022,.030)*n(p,ivec2(4,4));
    q+=vec2(.008,.013)*n(q,ivec2(16,8));
    vec2 q1=eddies(q,ivec2(16,8),1.6);
    vec2 cloud=.52*n(q+vec2(.31,.14),ivec2(8,8))+.74*n(q1,ivec2(16,8))
              +.63*n(q1,ivec2(32,16));
    vec2 r=q1+vec2(.005,.007)*n(q1,ivec2(32,32));
    r=eddies(r,ivec2(64,32),2.8);
    vec2 medium=.74*n(r,ivec2(64,32))+.48*n(r,ivec2(128,64));
    vec2 s=r+vec2(.0012,.0023)*n(r,ivec2(128,128));
    vec2 wisps=.64*n(s,ivec2(256,128))+.41*n(s,ivec2(512,256))
              +.29*n(s,ivec2(1024,512))+.20*n(p,ivec2(1024,1024));
    // The winding field hosts localized heating along short, folded contours.
    vec2 bend=n(s+.39,ivec2(64,32))+.30*medium+.16*wisps;
    vec2 heat=2.07*cloud+1.46*medium+1.13*wisps
             +(.68+.21*cloud)*exp(-bend*bend*22.);
    color=exp(6.8*tanh(vec4(heat*1.18,heat*1.72)/6.8));
}
