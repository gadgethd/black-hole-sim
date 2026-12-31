// In the compact list the first group is made of ordinary edges. The
// remaining pixels are near high-order images and receive a finer grid.
uniform sampler2D parents;
uniform ivec3 grid; // ordinary pixel count, ordinary side, high-order side
vec2 detectorPosition(int i,out float area){
    int split=grid.x*grid.y*grid.y;
    bool fine=i>=split;
    int n=fine?grid.z:grid.y;
    int j=fine?i-split:i;
    int pixel=(fine?grid.x:0)+j/(n*n);
    vec2 p=texelFetch(parents,ivec2(pixel%2048,pixel/2048),0).xy;
    area=1./float(n*n);
    return p+(vec2(j%n,(j/n)%n)+.5)/float(n);
}
