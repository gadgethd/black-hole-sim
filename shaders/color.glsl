// Shared linear-light observation palettes and camera response.
// A legend follows the same transfer function as the measured image.
vec3 heat(float t){
    vec3 a=mix(vec3(.012,.003,.065),vec3(.34,.032,.33),smoothstep(.0,.4,t));
    a=mix(a,vec3(1.0,.18,.047),smoothstep(.3,.75,t));
    return mix(a,vec3(2.3,1.95,.82),smoothstep(.68,1.,t));
}
vec3 shifted(float g){
    vec3 mid=vec3(.64,.64,.59);
    if(g<1.)return mix(vec3(.82,.045,.012),mid,smoothstep(.37,1.,g));
    return mix(mid,vec3(.014,.31,1.56),smoothstep(1.,1.48,g));
}
vec3 orderColor(float order){
    return order<.5?vec3(.056,.135,.18):order<1.5?vec3(.038,.91,.85):order<2.5?vec3(2.,.47,.019):vec3(3.,2.6,2.5);
}
vec3 develop(vec3 v){
    // Smooth shoulder, neutral black point. Map linear to display sRGB.
    v=max(v,vec3(0.));
    float peak=max(v.r,max(v.g,v.b));
    if(peak>1.4)v*=(1.4+log(1.+peak-1.4))/peak;
    v=v*(2.15*v+.041)/(v*(2.10*v+.71)+.14);
    v=clamp(v,0.,1.);
    return mix(12.92*v,1.055*pow(v,vec3(1./2.4))-.055,greaterThan(v,vec3(.0031308)));
}
