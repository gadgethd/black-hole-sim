#version 410 core
uniform sampler2D fontTex;
uniform sampler2D inset;
uniform float px;
in vec2 p;
in vec4 color;
flat in vec4 info;
flat in int kind;
layout(location=0) out vec4 result;
#include "color.glsl"
void main(){
    result=color;
    if(kind==1) result.a*=texture(fontTex,p).r;
    if(kind>=2){
        vec2 q=abs(p)-info.xy+info.z;
        float d=length(max(q,0.))+min(max(q.x,q.y),0.)-info.z;
        if(info.w>0.)d=abs(d)-.5*info.w;
        result.a*=clamp(.5-d*px,0.,1.);
        if(kind==3){
            vec2 uv=p/(2.*info.xy)*vec2(1.,-1.)+.5;
            result.rgb=texture(inset,uv).rgb;
        }else if(kind>=5){
            float t=clamp(.5+.5*p.x/info.x,0.,1.);
            float g=t<.5?mix(.37,1.,2.*t):mix(1.,1.48,2.*t-1.);
            vec3 radiance=kind==5?shifted(g):kind==7?orderColor(floor(4.*t)):heat(t);
            result.rgb=develop(radiance);
        }
    }
}
