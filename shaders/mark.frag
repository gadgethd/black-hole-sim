#version 410 core
// Two groups of sixteen exact mask bits. The first mask marks all
// refined pixels. The second identifies which need the finer grid.
#ifdef CUDA_MAP
uniform samplerBuffer transfer;
#else
uniform sampler2D transfer;
#endif
uniform vec2 resolution;
layout(location=0) out vec2 mask;
vec4 ray(ivec2 p){
    p=clamp(p,ivec2(0),ivec2(resolution)-1);
#ifdef CUDA_MAP
    return texelFetch(transfer,p.y*int(resolution.x)+p.x);
#else
    return texelFetch(transfer,p,0);
#endif
}
int level(vec4 a,vec4 b){
    float m=a.w>0.?round(a.y/8.):-1.;
    float n=b.w>0.?round(b.y/8.):-1.;
    if(max(m,n)>=2.)return 2;
    if(sign(a.w)!=sign(b.w))return max(m,n)==0.?1:2;
    if(a.w<=0.)return 0;
    if(m!=n)return 1;
    float delta=abs(a.y-b.y);
    bool steep=abs(a.x-b.x)>.04*min(a.x,b.x)||min(delta,6.2831853-delta)>.06;
    return steep?1:0;
}
void main(){
    int bits=0,fine=0;
    for(int j=0;j<16;j++){
        ivec2 p=4*ivec2(gl_FragCoord.xy)+ivec2(j%4,j/4);
        if(any(greaterThanEqual(p,ivec2(resolution))))continue;
        vec4 a=ray(p);
        int q=max(max(level(a,ray(p+ivec2(1,0))),level(a,ray(p-ivec2(1,0)))),
                  max(level(a,ray(p+ivec2(0,1))),level(a,ray(p-ivec2(0,1)))));
        if(q>0)bits|=1<<j;
        if(q>1)fine|=1<<j;
    }
    mask=vec2(bits,fine);
}
