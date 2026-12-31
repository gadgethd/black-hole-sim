#version 410 core
layout(location=0) out vec4 color;
uniform sampler2D source;
uniform sampler2D meanFlux;
void main(){
    ivec2 p=ivec2(gl_FragCoord.xy);
    color=texelFetch(source,p,0)/max(vec4(.00001),texelFetch(meanFlux,ivec2(0,p.y),0));
}
