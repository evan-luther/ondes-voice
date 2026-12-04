// Desktop demo: one short phrase on each tiroir timbre and two combinations, to demo.wav.
//
//   make demo        (or: c++ -std=c++17 -O2 -Iinclude -o build/render_wav examples/render_wav.cpp)
//
// The phrase is played as on the ribbon: the pitch slides between notes, vibrato comes in
// on held notes, and the intensity swells in and out.
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

#include "ondes/voice.h"

namespace
{
constexpr int kFs = 48000, kBlock = 48;

struct Note { float midi, seconds; };
const Note kPhrase[] = {{64, 0.6f}, {71, 0.6f}, {69, 0.4f}, {76, 1.8f}, {74, 0.5f}, {72, 0.5f}, {71, 2.2f}};

ondes::Tables tables;  // 15 MB: static, not on the stack

void Play(ondes::Voice& v, unsigned mask, std::vector<float>& out)
{
    float total = 0;
    for(const Note& n : kPhrase) total += n.seconds;
    float t = 0, held = 0, pitch = kPhrase[0].midi;
    size_t note = 0, start = out.size();
    out.resize(start + size_t((total + 0.8f) * kFs) / kBlock * kBlock);
    v.midi = pitch;
    for(size_t s = start; s < out.size(); s += kBlock, t += float(kBlock) / kFs)
    {
        float into = t - held;
        if(note + 1 < std::size(kPhrase) && into >= kPhrase[note].seconds)
            held += kPhrase[note++].seconds, into = t - held;
        pitch += (kPhrase[note].midi - pitch) * 0.08f;  // a ~12 ms slide along the ribbon
        float vibrato = 0.12f * std::fmin(std::fmax(into - 0.4f, 0.f) / 0.5f, 1.f) * std::sin(2 * float(M_PI) * 5.5f * t);
        float swell   = std::fmin(t / 0.25f, 1.f) * std::fmin(std::fmax(total - t, 0.f) / 0.6f, 1.f);
        v.Render(&out[s], kBlock, pitch + vibrato, 0.9f * swell, mask);
    }
    out.resize(out.size() + kFs / 2, 0.f);  // half a second between settings
}

void WriteWav(const char* path, const std::vector<float>& x)
{
    FILE*    f     = std::fopen(path, "wb");
    uint32_t bytes = uint32_t(x.size() * 2), rate = kFs, byte_rate = kFs * 2, fmt_size = 16, riff = 36 + bytes;
    uint16_t pcm = 1, channels = 1, align = 2, bits = 16;
    std::fwrite("RIFF", 1, 4, f), std::fwrite(&riff, 4, 1, f), std::fwrite("WAVEfmt ", 1, 8, f);
    std::fwrite(&fmt_size, 4, 1, f), std::fwrite(&pcm, 2, 1, f), std::fwrite(&channels, 2, 1, f);
    std::fwrite(&rate, 4, 1, f), std::fwrite(&byte_rate, 4, 1, f), std::fwrite(&align, 2, 1, f), std::fwrite(&bits, 2, 1, f);
    std::fwrite("data", 1, 4, f), std::fwrite(&bytes, 4, 1, f);
    for(float s : x)
    {
        int16_t v = int16_t(std::lround(32767 * s));
        std::fwrite(&v, 2, 1, f);
    }
    std::fclose(f);
}
} // namespace

int main()
{
    using namespace ondes;
    Build(tables);
    Voice v;
    v.T = &tables;
    v.fs = kFs;
    std::vector<float> out;
    const unsigned settings[] = {1u << kO, 1u << k8, 1u << kC, 1u << kG, 1u << kN, 1u << kS,
                                 1u << kO | 1u << k8, 1u << kO | 1u << k8 | 1u << kC | 1u << kG | 1u << kN};
    const char* names[] = {"O", "8", "C", "G", "N", "S", "O+8", "O+8+C+G+N"};
    for(int i = 0; i < 8; i++)
    {
        std::printf("%5.1f s  %s\n", double(out.size()) / kFs, names[i]);
        Play(v, settings[i], out);
    }
    WriteWav("demo.wav", out);
    std::printf("wrote demo.wav\n");
}
