// Convert the NASA Deep Star Maps 2020 galactic EXR, after lossless FFmpeg
// unpacking to planar gbrpf16le, into one GL_RGB9_E5 texel per uint32_t.
// Build and usage instructions are in this directory's README.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

namespace {
constexpr int width = 8192, height = 4096, rows_per_tile = 1024;
constexpr int pixels = width * height;

double half(std::uint16_t binary) {
    int e = binary >> 10;
    auto m = binary & 1023;
    if (e == 0) return std::ldexp(m, -24);
    if (e > 30) return -1; // sentinel for negative or non-finite input
    return std::ldexp(1024 + m, e - 25);
}

// Unsigned RGB with shared exponent. The 9-bit mantissas each represent m*2^(e-24).
std::uint32_t pack(double r, double g, double b) {
    const double high = std::max({r, g, b});
    int exponent = 0;
    std::frexp(high, &exponent);
    int e = high == 0.0 ? 0 : std::max(0, exponent + 15);
    if (e < 31 && std::ldexp(high, 24 - e) >= 511.5) ++e;
    auto channel = [e](double c) {
        return std::min(511u, static_cast<std::uint32_t>(std::ldexp(c, 24 - e) + 0.5));
    };
    return channel(r) | (channel(g) << 9) | (channel(b) << 18) | (std::uint32_t(e) << 27);
}
} // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::fprintf(stderr, "usage: %s INPUT.gbrpf16le OUTPUT_DIRECTORY\n", argv[0]);
        return 1;
    }
    const std::uint16_t endian = 1;
    if (*reinterpret_cast<const unsigned char*>(&endian) != 1) {
        std::fprintf(stderr, "pack requires a little-endian host\n");
        return 1;
    }
    std::ifstream input(argv[1], std::ios::binary);
    std::vector<std::uint16_t> frame(3 * pixels);
    if (!input.read(reinterpret_cast<char*>(frame.data()), frame.size() * 2) ||
        input.peek() != std::char_traits<char>::eof()) {
        std::fprintf(stderr, "expected one 8192x4096 planar gbrpf16le frame\n");
        return 1;
    }
    const std::filesystem::path directory(argv[2]);
    std::ofstream output;
    std::array<double, 65536> value{};
    for (unsigned i = 0; i < value.size(); ++i) value[i] = half(i);
    std::array<unsigned, 65536> count{};
    double sum = 0, error = 0;
    int brightest = 0;
    unsigned highest = 0;
    std::array<std::uint32_t, width> row{};
    for (int y = 0; y < height; ++y) {
        if (y % rows_per_tile == 0) {
            const auto tile = directory / ("gaia_" + std::to_string(y / rows_per_tile) + ".rgb9e5");
            output.open(tile, std::ios::binary);
            if (!output) {
                std::fprintf(stderr, "cannot open %s\n", tile.string().c_str());
                return 1;
            }
        }
        for (int x = 0; x < width; ++x) {
            const int i = y * width + x;
            const auto go = frame[i], bo = frame[i + pixels], ro = frame[i + 2 * pixels];
            const double r = value[ro], g = value[go], b = value[bo];
            const auto index = std::max({ro, go, bo});
            if (value[index] < 0 || value[index] > 65408) {
                std::fprintf(stderr, "unsupported EXR value at %d,%d\n", x, y);
                return 1;
            }
            if (index > highest) {
                highest = index;
                brightest = i;
            }
            ++count[index];
            const auto word = pack(r, g, b);
            row[x] = word;
            const int pow2 = int(word >> 27) - 24;
            sum += r + g + b;
            error += std::abs(r - std::ldexp(word & 511, pow2))
                   + std::abs(g - std::ldexp((word >> 9) & 511, pow2))
                   + std::abs(b - std::ldexp((word >> 18) & 511, pow2));
        }
        output.write(reinterpret_cast<char*>(row.data()), width * 4);
        if ((y+1) % rows_per_tile == 0) {
            output.close();
            if (!output) {
                std::fprintf(stderr, "unable to finish tile in %s\n", argv[2]);
                return 1;
            }
        }
    }
    std::printf("Peak channel %.8g at (%d,%d), RGB mean %.8g, normalized L1 error %.8g\n",
                value[highest], brightest % width, brightest / width, sum / (3 * pixels), error / sum);
    for (double p : {0.5, 0.9, 0.99, 0.999, 0.9999, 0.99999, 0.999999}) {
        int accumulated = 0;
        for (unsigned i = 0; i < count.size(); ++i) {
            accumulated += count[i];
            if (accumulated >= pixels * p) {
                std::printf("p%g max(r,g,b) = %.8g\n", p * 100, value[i]);
                break;
            }
        }
    }
    return 0;
}
