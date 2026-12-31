#pragma once
#include "gl.hpp"
#include <array>
#include <cstdint>
#include <vector>

namespace umbra {
// Little-endian sparse records. Each populated cell stores integrated RGB
// and a 10-bit subcell address, all exactly representable as GL_HALF_FLOAT.
inline void loadStars(GLuint& id){
    constexpr int width=4096,height=2048;
    using Cell=std::array<std::uint16_t,4>;
    struct Record { std::uint32_t index; Cell value; };
    static_assert(sizeof(Cell)==8&&sizeof(Record)==12);
    std::vector<Record> points(1177424);
    std::ifstream file(root/"assets"/"sky"/"hiptyc.bin",std::ios::binary);
    if(!file.read(reinterpret_cast<char*>(points.data()),std::streamsize(points.size()*sizeof(Record)))||
       file.peek()!=std::char_traits<char>::eof())
        throw std::runtime_error("Stellar atlas missing or incomplete. Keep the assets folder with Umbra.");
    std::vector<Cell> image(width*height);
    std::uint32_t next=0;
    for(const auto& p:points){
        if(p.index<next||p.index>=image.size()||p.value[0]>=0x7c00||p.value[1]>=0x7c00||
           p.value[2]>=0x7c00||p.value[3]>0x63fe)
            throw std::runtime_error("Invalid packed stellar atlas.");
        image[p.index]=p.value;
        next=p.index+1;
    }
    glGenTextures(1,&id);
    tex(9,id);
    params(GL_TEXTURE_2D,GL_LINEAR_MIPMAP_LINEAR,GL_REPEAT);
    glTexParameteri(GL_TEXTURE_2D,GL_TEXTURE_WRAP_T,GL_CLAMP_TO_EDGE);
    glTexImage2D(GL_TEXTURE_2D,0,GL_RGBA16F,width,height,0,GL_RGBA,GL_HALF_FLOAT,image.data());
    // The coarse filter uses RGB only. Offsets are read from level zero.
    glGenerateMipmap(GL_TEXTURE_2D);
    ensureGL("Stellar atlas");
}
}
