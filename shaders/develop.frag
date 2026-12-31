#version 410 core
layout(location=0) in vec2 uv;
layout(location=0) out vec4 color;
uniform sampler2D source;
uniform sampler2D scatter;
uniform float exposure, optical, scatterNorm;
uniform int upscale,thermal;
#include "color.glsl"
vec3 resample(){
    // Separable Catmull-Rom with the centre taps combined in hardware.
    vec2 sz=vec2(textureSize(source,0));
    vec2 p=uv*sz;
    vec2 c=floor(p-.5)+.5;
    vec2 f=p-c;
    vec2 w0=f*(-.5+f*(1.-.5*f));
    vec2 w1=1.+f*f*(-2.5+1.5*f);
    vec2 w3=f*f*(-.5+.5*f);
    vec2 w2=1.-w1-w0-w3;
    vec2 m=w1+w2;
    vec2 mid=(c+w2/m)/sz,lo=(c-1.)/sz,hi=(c+2.)/sz;
    vec3 a=texture(source,mid).rgb*(m.x*m.y);
    a+=texture(source,vec2(lo.x,mid.y)).rgb*(w0.x*m.y);
    a+=texture(source,vec2(hi.x,mid.y)).rgb*(w3.x*m.y);
    a+=texture(source,vec2(mid.x,lo.y)).rgb*(m.x*w0.y);
    a+=texture(source,vec2(mid.x,hi.y)).rgb*(m.x*w3.y);
    return max(a/max(.85,1.-(w0.x+w3.x)*(w0.y+w3.y)),vec3(0.));
}
void main(){
    vec3 direct=upscale!=0?resample():texture(source,uv).rgb;
    vec3 v=direct;
    if(optical>0.)v=mix(direct,texture(scatter,uv).rgb*scatterNorm, optical);
    v=max(v*exposure,vec3(0.));
    vec3 s=develop(v);
    if(thermal!=0){
        vec3 rgb=v*(.28+1.57*v/(.036+v));
        rgb=rgb/(1.+rgb);
        s=mix(12.92*rgb,1.055*pow(rgb,vec3(1./2.4))-.055,greaterThan(rgb,vec3(.0031308)));
    }
    float d=fract(52.982*fract(dot(gl_FragCoord.xy,vec2(.06711056,.00583715))));
    color=vec4(s+(d-.5)/255.,1.);
}
