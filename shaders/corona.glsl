// Exterior only. Mino parameter λ has dℓ_em = Σ dλ / g. Optically
// thin, isotropic *bolometric* emissivity then gives dI = j g³ Σ dλ.
uniform float uRange;
vec2 moments=vec2(0.);
vec2 emission(float u,float z,float horizon,System f){
    if(u*uRange<=1. || u*horizon>=1.)return vec2(0.);
    float u2=u*u,sin2=clamp(1.-z*z,0.,1.);
    float sigma=1.+f.aa*u2*z*z;
    float area=(1.+f.aa*u2)*sigma+2.*f.aa*u2*u*sin2;
    float delta=max(0.,(1.-horizon*u)*(1.-(2.-horizon)*u));
    // Prescribe subluminal prograde azimuthal speed in the local ZAMO
    // frame. The combination v / sqrt(g_phi_phi) is regular at the pole.
    float omega=u*(2.*f.a*u2+.84*sqrt(delta*u)*sigma)/area;
    float lapse2=delta*sigma/area;
    float g=sqrt(lapse2*(1.-.84*.84*u*sin2))/max(f.E-omega*f.L,1.e-12);
    float r=1./u;
    float window=smoothstep(horizon,horizon+.8,r)*smoothstep(0.,.52,1.-r/uRange);
    float vertical=exp(-.5*z*z/(.177*.177));
    float dI=36.*u*sigma*vertical*window*g*g*g;
    return vec2(dI,dI*g);
}
