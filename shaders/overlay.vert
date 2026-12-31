#version 410 core
layout(location=0) in vec2 xy;
layout(location=1) in vec2 coord;
layout(location=2) in vec4 tint;
layout(location=3) in vec4 data;
layout(location=4) in float mode;
uniform vec2 size;
out vec2 p;
out vec4 color;
flat out vec4 info;
flat out int kind;
void main(){
    p=coord;
    color=tint;
    info=data;
    kind=int(mode);
    gl_Position=vec4(xy/size*vec2(2.,-2.)+vec2(-1.,1.),0.,1.);
}
