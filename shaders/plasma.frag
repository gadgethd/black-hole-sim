#version 410 core
layout(location=0) in vec2 uv;
layout(location=0) out vec3 light;
uniform sampler2D integral;
uniform sampler1D planck;
uniform float gain,temperature;
void main(){
    // Use a single emission-weighted Doppler shift for the false color.
    // Brightness comes from the full integral, independently of the tint.
    vec2 m=texture(integral,uv).rg;
    float mean=m.y/max(1.e-10,m.x);
    float k=clamp(temperature*mean,800.,20000.);
    vec3 rgb=textureLod(planck,(k-800.)/19200.,0.).rgb;
    light=rgb*min(gain*m.x,2000.);
}
