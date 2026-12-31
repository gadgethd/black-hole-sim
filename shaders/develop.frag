#version 410 core
layout(location=0) in vec2 uv;
layout(location=0) out vec4 color;
uniform sampler2D source;
uniform sampler2D scatter;
uniform float exposure, optical, scatterNorm;
uniform int upscale;
vec3 develop(vec3 v){
    // Smooth shoulder, neutral black point. Map linear to display sRGB.
    v=max(v,vec3(0.));
    float peak=max(v.r,max(v.g,v.b));
    if(peak>1.4)v*=(1.4+log(1.+peak-1.4))/peak;
    v=v*(2.15*v+.041)/(v*(2.10*v+.71)+.14);
    v=clamp(v,0.,1.);
    return mix(12.92*v,1.055*pow(v,vec3(1./2.4))-.055,greaterThan(v,vec3(.0031308)));
}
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
    vec3 s=develop(v*exposure);
    float d=fract(52.982*fract(dot(gl_FragCoord.xy,vec2(.06711056,.00583715))));
    color=vec4(s+(d-.5)/255.,1.);
}
