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
    // Wind a positive emissivity field through a hierarchy of eddies.
    // Integer changes of basis keep the slanted filaments periodic.
    vec2 p=uv;
    vec2 q=p+vec2(.012,.014)*n(p,ivec2(8,16));
    q+=vec2(.005,.004)*n(q,ivec2(16,32));
    q=eddies(q,ivec2(16,16),4.4);
    q+=vec2(.0026,.0024)*n(q,ivec2(64,64));
    q=eddies(q,ivec2(64,64),3.6);
    q+=vec2(.0011,.00084)*n(q,ivec2(256,256));
    vec2 diagonal=mat2(1.,1.,-1.,1.)*q;
    vec2 coarse=.51*n(p,ivec2(8,16))+.67*n(q,ivec2(32,32))
               +.56*n(diagonal,ivec2(32,64));
    vec2 fine=.63*n(q,ivec2(128,128))+.58*n(diagonal,ivec2(256,128))
             +.43*n(q,ivec2(512,512))+.36*n(q,ivec2(1024,512))
             +.25*n(p,ivec2(1024,1024));
    // Heating concentrates near thin, folded reversals of a passive
    // scalar, with the strongest filaments localized in denser eddies.
    vec2 fold=n(q,ivec2(64,64))+.42*n(diagonal,ivec2(128,64))+.21*fine;
    vec2 heat=1.53*coarse+1.77*fine
             +(1.26+.26*coarse)*exp(-fold*fold*72.);
    color=exp(min(vec4(9.7),vec4(heat*1.19,heat*1.68)));
}
