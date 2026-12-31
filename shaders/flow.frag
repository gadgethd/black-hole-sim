#version 410 core
// Two independent periodic surface-density fields. The axes are azimuth
// and logarithmic radius. This is a source model, never a screen-space warp.
layout(location=0) out vec2 color;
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
void main(){
    ivec2 xy=ivec2(gl_FragCoord.xy);
    vec2 p=(vec2(xy)+.5)/vec2(2048.);
    vec2 eddy=n(p,ivec2(16,32));
    vec2 curl=n(p+eddy*.009,ivec2(16,32));
    vec2 q=p+vec2(.013,.010)*eddy+vec2(.009,.005)*curl;
    q+=vec2(.004,.002)*n(q,ivec2(64,128));
    vec2 fine=q+vec2(.002,.0015)*n(q,ivec2(128,256));
    vec2 density =
          .28*n(p,ivec2(8,8))
        + .40*n(q,ivec2(16,32))
        + .52*n(q,ivec2(32,64))
        + .53*n(fine,ivec2(32,128))
        + .56*n(fine,ivec2(64,256))
        + .51*n(fine,ivec2(128,512))
        + .38*n(fine,ivec2(256,1024))
        + .24*n(fine,ivec2(512,1024));
    color=1.74*density;
}
