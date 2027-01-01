#version 410 core
layout(location=0) in vec2 uv;
layout(location=0) out vec4 material;
uniform float altitude;
vec3 randomCell(ivec3 cell){
    uvec3 q=uint(cell.x)*uvec3(1597334677u,3812015801u,2798796415u)
           +uint(cell.y)*uvec3(747796405u,277803737u,2891336453u)
           +uint(cell.z)*uvec3(2246822519u,3266489917u,2654435761u);
    q^=q>>16;q*=0x7feb352du;q^=q>>15;q*=0x846ca68bu;q^=q>>16;
    return vec3(q)*(2./4294967296.)-1.;
}
vec3 slab(ivec2 a,ivec2 b,int z,vec2 t){
    return mix(mix(randomCell(ivec3(a,z)),randomCell(ivec3(b.x,a.y,z)),t.x),
               mix(randomCell(ivec3(a.x,b.y,z)),randomCell(ivec3(b,z)),t.x),t.y);
}
vec3 field(vec3 p,ivec3 cells){
    p*=vec3(cells);
    ivec3 a=ivec3(floor(p))&(cells-1),b=(a+1)&(cells-1);
    vec3 t=fract(p);t=t*t*t*(t*(t*6.-15.)+10.);
    return mix(slab(a.xy,b.xy,a.z,t.xy),slab(a.xy,b.xy,b.z,t.xy),t.z);
}
void main(){
    vec3 p=vec3(uv,altitude);
    // A hierarchy of advected eddies with folds on the smaller scales.
    // Integer lattice periods allow the sheared volume to tile in 3D.
    vec3 a=field(p,ivec3(8,4,4));
    vec3 q=p+vec3(.080,.074,.071)*a.yzx;
    vec3 b=field(q,ivec3(16,8,8));
    q+=vec3(.031,.043,.035)*b.zyx;
    vec3 c=field(q,ivec3(32,16,16));
    q+=vec3(.013,.019,.017)*c;
    vec3 d=field(q,ivec3(64,32,32));
    q+=vec3(.007,.009,.008)*d.zxy;
    vec3 e=field(q,ivec3(128,64,64));
    vec3 n=.96*a+1.18*b+.93*c+.7*d+.52*e;
    float sheet=c.y+.49*d.x+.26*e.z;
    material=vec4(.5+.26*n,exp(-sheet*sheet*51.));
}
