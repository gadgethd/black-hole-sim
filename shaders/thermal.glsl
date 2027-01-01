// False colour for thermal disc light. The palette is normalized to unit linear
// sRGB luminance so it cannot change the bolometric intensity field.
vec3 thermalPalette(float k){
    vec3 c=mix(vec3(.44,.263,.26),vec3(1.,.135,.081),smoothstep(300.,1600.,k));
    c=mix(c,vec3(1.,.231,.124),smoothstep(1360.,2850.,k));
    c=mix(c,vec3(1.,.61,.183),smoothstep(2850.,4550.,k));
    c=mix(c,vec3(1.,.91,.382),smoothstep(3870.,5700.,k));
    c=mix(c,vec3(.91,.94,1.),smoothstep(5800.,9800.,k));
    c=mix(c,vec3(.58,.73,1.),smoothstep(9800.,16500.,k));
    return c/dot(c,vec3(.2126,.7152,.0722));
}
float heatingWindow(float x){
    return smoothstep(0.,.23,x)*smoothstep(.12,.76,x);
}
