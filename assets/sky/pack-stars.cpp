// Extract compact sources from NASA SVS 4851, Hipparcos/Tycho 16K galactic.
// See README.md for the exact source, attribution and conversion commands.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <unordered_map>
#include <vector>

namespace {
constexpr int width=16384, height=8192, pixels=width*height;
constexpr int side=4, columns=width/side, rows=height/side;
using Integer=std::int64_t;

// The input has nonnegative binary16 samples <= 1. Scale by 2^24,
// making even the smallest subnormal an exact nonnegative integer.
std::uint32_t unpack(std::uint16_t x){
    int e=x>>10;
    return e ? (1024u+(x&1023u))<<(e-1) : x;
}

// Round a nonnegative value into binary16. A carry from the significand
// advances the exponent, including at the subnormal/normal boundary.
std::uint16_t half(double x){
    if(x==0)return 0;
    int e=0;
    std::frexp(x,&e);
    int shift=std::max(0,e+13);
    return static_cast<std::uint16_t>(shift*1024+std::nearbyint(std::ldexp(x,24-shift)));
}

struct Source {
    Integer r=0,g=0,b=0,dx=0,dy=0;
    Integer weight() const { return r+2*g+b; }
};

// Coordinate in 1/32 cell units, with longitude measured continuously
// about the peak. Round down at cell boundaries, including negative x.
int quantize(int peak,Integer moment,Integer total){
    return 8*peak+4+int(8*moment/total)-(8*moment%total<0);
}
struct Cell {
    Integer weight=0;
    int peak=0;
    std::array<std::uint16_t,4> value{};
};
}

int main(int argc,char** argv){
    if(argc!=3){
        std::fprintf(stderr,"usage: %s INPUT.gbrpf16le hiptyc.bin\n",argv[0]);
        return 1;
    }
    std::uint16_t one=1;
    if(!*reinterpret_cast<unsigned char*>(&one)){
        std::fprintf(stderr,"Use a little-endian host.\n");
        return 1;
    }
    std::ifstream input(argv[1],std::ios::binary);
    std::vector<std::uint16_t> data(3*pixels);
    if(!input.read(reinterpret_cast<char*>(data.data()),std::streamsize(data.size()*2))||
       input.peek()!=std::char_traits<char>::eof()||
       *std::max_element(data.begin(),data.end())>0x3c00){
        std::fprintf(stderr,"Expected a 16384x8192 GBR binary16 frame with channels in [0,1].\n");
        return 1;
    }
    std::vector<std::uint32_t> light(pixels);
    for(int i=0;i<pixels;++i)
        light[i]=2*unpack(data[i])+unpack(data[i+pixels])+unpack(data[i+2*pixels]);

    // Follow each lit sample uphill to a local maximum. The lower
    // raster index breaks ties on plateaus. Only longitude wraps.
    std::unordered_map<int,Source> sources;
    sources.reserve(1400000);
    for(int i=0;i<pixels;++i){
        if(!light[i])continue;
        int peak=i;
        for(;;){
            int x=peak%width,y=peak/width,next=peak;
            for(int row=std::max(0,y-1);row<=std::min(height-1,y+1);++row)
                for(int col=x-1;col<=x+1;++col){
                    int j=width*row+((col+width)%width);
                    if(light[j]>light[next]||(light[j]==light[next]&&j<next))next=j;
                }
            if(next==peak)break;
            peak=next;
        }
        auto& s=sources[peak];
        s.r+=unpack(data[i+2*pixels]);
        s.g+=unpack(data[i]);
        s.b+=unpack(data[i+pixels]);
        int dx=(i%width-peak%width+3*width/2)%width-width/2;
        s.dx+=Integer(light[i])*dx;
        s.dy+=Integer(light[i])*(i/width-peak/width);
    }

    // Keep the dominant source in each cell. A stable raster tie-break
    // makes the packed output independent of hash table iteration order.
    std::vector<Cell> atlas(columns*rows);
    Integer emitted=0,kept=0;
    for(const auto& pair:sources){
        int i=pair.first;
        const Source& s=pair.second;
        auto weight=s.weight();
        emitted+=weight;
        int x=quantize(i%width,s.dx,weight);
        int y=quantize(i/width,s.dy,weight);
        x=(x+32*columns)%(32*columns);
        Cell& c=atlas[(y/32)*columns+x/32];
        if(c.weight>weight||(c.weight==weight&&c.peak<i))continue;
        c.weight=weight;c.peak=i;
        // Undo the 2^24 fixed-point scale, then apply the chosen display
        // normalization of 1/4 to each unresolved source's integrated RGB.
        c.value={half(s.r*0x1p-26),half(s.g*0x1p-26),half(s.b*0x1p-26),half((y%32)*32+x%32)};
    }

    std::ofstream output(argv[2],std::ios::binary);
    int count=0;
    for(std::uint32_t i=0;i<atlas.size();++i){
        const auto& c=atlas[i];
        if(!c.weight)continue;
        output.write(reinterpret_cast<const char*>(&i),4);
        output.write(reinterpret_cast<const char*>(c.value.data()),8);
        kept+=c.weight;
        ++count;
    }
    output.close();
    if(!output){
        std::fprintf(stderr,"Could not write packed sources.\n");
        return 1;
    }
    std::printf("%zu peaks, %d packed sources, %.6f%% of the input R+2G+B sum\n",
                sources.size(),count,100.*double(kept)/double(emitted));
}
