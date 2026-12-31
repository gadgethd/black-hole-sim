#version 410 core
#define UMBRA_REFINE
#include "geodesic.frag"
#include "quadrature.glsl"
uniform int count;
layout(location=0) out vec4 ray;
void main(){
    int i=int(gl_FragCoord.x)+int(gl_FragCoord.y)*2048;
    if(i>=count)discard;
    float area;
    ray=tracePixel(detectorPosition(i,area));
}
