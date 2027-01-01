// NASA SVS 4851. Independent Milky Way and Hipparcos/Tycho layers.
uniform sampler2D starMap;

mat2 rot(float a){float c=cos(a),s=sin(a);return mat2(c,s,-s,c);}
vec2 galaxy(vec3 d,float azimuth){
    const float pi=3.14159265358979;
    const float tau=2.*pi;
    // At infinity Kerr–Schild azimuth becomes Cartesian azimuth.
    d.xy=rot(azimuth-2.78)*d.xy;
    d.yz=rot(-.49)*d.yz;
    d.xz=rot(.28)*d.xz;
    // The second atan retains angular resolution near the poles.
    float lon=atan(d.y,abs(d.x)<1.e-20?1.e-20:d.x);
    float lat=atan(d.z,max(1.e-20,length(d.xy)));
    return vec2(.5-lon/tau,.5-lat/pi);
}

vec3 starField(vec2 st,vec2 dx,vec2 dy,float rows){
    const vec2 grid=vec2(4096.,2048.);
    // Map the detector's Gaussian core through the local ray Jacobian.
    // In cell units the covariance is sigma^2 J J^T + epsilon^2 I.
    float sigma=max(.53,rows*(.585/2160.));
    vec2 x=dx*grid*sigma,y=dy*grid*sigma;
    const float floorVar=.010*.010;
    vec2 var=x*x+y*y+vec2(floorVar);
    float major=max(var.x,var.y);
    // Keep the wider footprints in the area-averaged mip chain. This
    // also covers mixed endpoints, seams at the poles and extreme bends.
    vec3 coarse=textureGrad(starMap,st,dx,dy).rgb;
    if(major>=.44*.44)return coarse;
    float shear=x.x*x.y+y.x*y.y;
    float det=max(var.x*var.y-shear*shear,floorVar*floorVar);
    vec3 quadratic=vec3(var.y,-2.*shear,var.x)*(-.72134752/det);
    vec2 p=st*grid;
    ivec2 tile=ivec2(floor(p));
    vec2 uv=fract(p);
    vec3 rgb=vec3(0.);
    for(int j=-1;j<=1;j++){
        int row=tile.y+j;
        if(row<0||row>=2048)continue;
        for(int i=-1;i<=1;i++){
            vec4 s=texelFetch(starMap,ivec2((tile.x+i)&4095,row),0);
            vec2 subcell=vec2(mod(s.a,32.),floor(s.a/32.));
            vec2 v=vec2(i,j)+(subcell+.5)/32.-uv;
            float e=dot(quadratic,v.xxy*v.xyy);
            // 86% in the core, 14% in a wing twice as wide. Its area
            // is four times larger, so the second amplitude is .14/4.
            rgb+=s.rgb*(.86*exp2(e)+.035*exp2(.25*e));
        }
    }
    rgb*=.15915494*inversesqrt(det);
    return mix(rgb,coarse,smoothstep(.29*.29,.44*.44,major));
}

vec3 skyImage(vec3 d,vec4 hx,vec4 hy,float azimuth,float rows){
    vec2 st=galaxy(d,azimuth);
    // Differentiate only along rays that reach the sky. A missing
    // neighbor broadens the estimate and selects the mip fallback.
    vec2 dx=hx.w<0.?galaxy(hx.xyz,azimuth)-st:vec2(.00075,0.);
    vec2 dy=hy.w<0.?galaxy(hy.xyz,azimuth)-st:vec2(0.,.00075);
    dx.x-=round(dx.x);
    dy.x-=round(dy.x);
    return .77*textureGrad(skymap,st,dx,dy).rgb+4.4*starField(st,dx,dy,rows);
}

#ifndef UMBRA_GAS
vec3 skyLight(vec3 d,float g,vec4 hx,vec4 hy){
    vec3 stars=skyImage(d,hx,hy,phiCamera,float(height));
    // The maps contain broadband RGB. Use a representative photosphere
    // for the approximate spectral shift, with relative layer exposures.
    if(layer==5)return min(stars*skyGain*photopic(6100.*g)/photopic(6100.),vec3(2000.));
    vec3 tint=illuminant(6100.*g)/illuminant(6100.);
    return min(stars*vec3(.83,.94,1.22)*tint*skyGain*pow4(min(12.,g)),vec3(2000.));
}
#endif
