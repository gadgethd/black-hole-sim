#version 410 core
in vec3 moment;
layout(location=0) out vec4 sums;
void main(){sums=vec4(moment,0.);}
