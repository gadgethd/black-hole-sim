#version 410 core
layout(location=0) out vec4 color;
uniform sampler2D source;
void main(){
    ivec2 p=ivec2(gl_FragCoord.xy);
    vec4 total=vec4(0.);
    for(int i=0;i<64;i++)total+=texelFetch(source,ivec2(p.x*64+i,p.y),0);
    color=total*(1./64.);
}
