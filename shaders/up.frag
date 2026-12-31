#version 410 core
layout(location=0) in vec2 uv;
layout(location=0) out vec3 color;
uniform sampler2D source;
uniform float weight;
void main(){
    vec2 d=.64/vec2(textureSize(source,0));
    vec2 e=vec2(d.x,-d.y);
    vec3 a=texture(source,uv+d).rgb+texture(source,uv-d).rgb;
    a+=texture(source,uv+e).rgb+texture(source,uv-e).rgb;
    color=a*(.25*weight);
}
