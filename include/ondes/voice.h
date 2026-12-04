// ondes-voice: the sound of the ondes Martenot, header-only C++17, no dependencies.
// The tiroir timbres are band-limited single-cycle tables, one per whole tone, mixed per sample.
// https://github.com/evan-luther/ondes-voice  -  GPL-3.0-or-later
//
// Timbre keys follow J. Loriod, "Technique de l'onde electronique" (1993), fig. 2, with
// shapes and mixer levels from the Model 7 boards JB3/JB4 (ondes.net/schematics):
//   O  ondes      ondes No. 169 tube voice, tube_tables.h (tools/tube_model.cpp gen)
//   8  octaviant  full-wave rectified sine: even harmonics only
//   C  creux      triangle clipped by back-to-back zeners
//   G  gambe      50 % square
//   N  nasillard  fixed-width one-shot pulse every cycle (a fixed formant)
//   S  souffle    white noise from a zener
#pragma once
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <utility>

#include "tube_tables.h"

namespace ondes
{
enum Timbre { kO, k8, kC, kG, kN, kS, kTimbres };
constexpr int kWaves = kS;  // O..N are tables; S is noise

constexpr int   kLen    = 16384;   // samples per table: linear-interpolation images < -70 dB
constexpr int   kTables = tube::kTables;
constexpr float kBandHz = 20000;   // table j holds the harmonics below this at its own pitch
constexpr float kClip   = 0.8f;    // C: clip level / triangle peak; JB1 asks only "leger ecretage"
constexpr float kPulseS = 100e-6f; // N: JB4 one-shot, 47 kOhm * 4.7 nF recovering from a ~8 V edge
// Vpp of each timbre at the Model 7 mixer output (JB3 sheet: O 14, 8 6.5, C 7.5, G 3, N 6)
// divided by the Vpp of its table (O at A4 2, 8 1, C 2 * kClip, G 2, N 1).
constexpr float kLevel[kWaves] = {14 / 2.f, 6.5f, 7.5f / (2 * kClip), 3 / 2.f, 6.f};
constexpr float kNoise   = 4.3f;   // S: peak of uniform noise; its RMS is half the O sine's

inline double TableHz(int j)
{
    return 440 * std::exp2((tube::kFirstMidi + tube::kStep * j - 69) / 12.0);
}

// Cosine and sine coefficients of harmonic n >= 1 of timbre t at table j.
inline void Harmonic(int t, int j, int n, float& a, float& b)
{
    constexpr float pi = 3.14159265f;
    a = b = 0;
    switch(t)
    {
        case kO:
            if(n <= tube::kStart[j + 1] - tube::kStart[j])
            {
                a = tube::kHarm[tube::kStart[j] + n - 1][0];
                b = tube::kHarm[tube::kStart[j] + n - 1][1];
            }
            break;
        case k8:
            if(n % 2 == 0) a = -4 / (pi * (float(n) * n - 1));
            break;
        case kC:
            if(n % 2) b = 8 / (pi * pi * n * n) * std::sin(n * kClip * pi / 2);
            break;
        case kG:
            if(n % 2) b = 4 / (pi * n);
            break;
        case kN:
        {
            float w = 2 * pi * n * kPulseS * float(TableHz(j));  // high for kPulseS from phase 0
            a       = std::sin(w) / (pi * n);
            b       = (1 - std::cos(w)) / (pi * n);
            break;
        }
    }
}

// Every timbre at every whole tone: 15 MB, filled once by Build (about a second on a Daisy
// Seed; put it in SDRAM there). One Tables serves any number of voices.
struct Tables
{
    float w[kWaves][kTables][kLen + 1];  // + a copy of sample 0 for interpolation
    float out_gain;                      // any timbre subset, any pitch: |output| <= 0.95
};

// Radix-2 FFT for Build (and tools/tube_model.cpp analysis): 192 KB, keep it out of SDRAM.
struct Fft
{
    float re[kLen], im[kLen], c[kLen / 2], s[kLen / 2];

    void Twiddles()
    {
        for(int m = 0; m < kLen / 2; m++)
        {
            c[m] = float(std::cos(2 * M_PI * m / kLen));
            s[m] = float(std::sin(2 * M_PI * m / kLen));
        }
    }
    // In place, unnormalized: z[k] <- sum_n z[n] exp(+2 pi i n k / N), N a power of 2 <= kLen.
    void Inverse(int N)
    {
        for(int i = 1, j = 0; i < N; i++)
        {
            int bit = N >> 1;
            for(; j & bit; bit >>= 1) j ^= bit;
            j ^= bit;
            if(i < j) std::swap(re[i], re[j]), std::swap(im[i], im[j]);
        }
        for(int len = 2; len <= N; len <<= 1)
            for(int k = 0, h = len / 2; k < h; k++)
            {
                const float wr = c[k * (kLen / len)], wi = s[k * (kLen / len)];
                for(int i = k; i < N; i += len)
                {
                    float xr = re[i + h] * wr - im[i + h] * wi, xi = re[i + h] * wi + im[i + h] * wr;
                    re[i + h] = re[i] - xr;
                    im[i + h] = im[i] - xi;
                    re[i] += xr;
                    im[i] += xi;
                }
            }
    }
};

inline void Build(Tables& T)
{
    static Fft F;
    F.Twiddles();
    for(int t = 0; t < kWaves; t++)
        for(int j = 0; j < kTables; j++)
        {
            std::fill(F.re, F.re + kLen, 0.f);
            std::fill(F.im, F.im + kLen, 0.f);
            const int nh = std::min(kLen / 2 - 1, int(kBandHz / TableHz(j)));
            for(int n = 1; n <= nh; n++)
            {
                float a, b;
                Harmonic(t, j, n, a, b);
                F.re[n] = a;  // real part of (a - ib) e^{i w} = a cos w + b sin w
                F.im[n] = -b;
            }
            F.Inverse(kLen);
            std::copy(F.re, F.re + kLen, T.w[t][j]);
            T.w[t][j][kLen] = F.re[0];
        }
    // Worst case over every timbre subset: at each sample all positive or all negative terms.
    float peak = 0;
    for(int j = 0; j < kTables; j++)
        for(int k = 0; k < kLen; k++)
        {
            float pos = 0, neg = 0;
            for(int t = 0; t < kWaves; t++)
            {
                float v = kLevel[t] * T.w[t][j][k];
                (v > 0 ? pos : neg) += std::fabs(v);
            }
            peak = std::max(peak, std::max(pos, neg));
        }
    T.out_gain = 0.95f / (peak + kNoise);
}

// One monophonic voice. Set T (and fs if not 48 kHz), then call Render once per block.
struct Voice
{
    const Tables* T      = nullptr;
    float         fs     = 48000;
    float         phase  = 0, midi = 60, gain = 0;
    float         level[kTimbres] = {};  // mixer gains, ramped when keys change
    uint32_t      noise  = 1;

    // Render n samples, gliding linearly across the block to midi_to (MIDI note number,
    // fractional for glides and vibrato) and gain_to (0..1, the intensity key or touche).
    // Bit t of mask enables timbre t (1 << kO | 1 << kG, ...); enabled timbres are summed
    // as on the instrument, and the output never exceeds +-0.95.
    void Render(float* out, int n, float midi_to, float gain_to, unsigned mask)
    {
        const float ramp = 1 - std::exp(-1 / (0.005f * fs));  // 5 ms: no key clicks or bounce
        const float dm = (midi_to - midi) / n, dg = (gain_to - gain) / n;
        for(int i = 0; i < n; i++)
        {
            midi += dm;
            gain += dg;
            for(int t = 0; t < kTimbres; t++)
            {
                float target = (mask >> t & 1) ? (t == kS ? kNoise : kLevel[t]) : 0;
                float d      = target - level[t];
                level[t]     = std::fabs(d) < 1e-5f ? target : level[t] + ramp * d;
            }
            const float pos = (midi - tube::kFirstMidi) / tube::kStep;
            const int   j   = std::clamp(int(std::floor(pos)), 0, kTables - 2);
            const float fr  = std::clamp(pos - j, 0.f, 1.f);
            const float x   = phase * kLen;
            const int   k   = std::min(int(x), kLen - 1);
            const float px  = x - k;
            float       s   = 0;
            for(int t = 0; t < kWaves; t++)
            {
                if(level[t] == 0) continue;
                const float* a  = T->w[t][j] + k;
                const float* b  = T->w[t][j + 1] + k;
                const float  va = a[0] + px * (a[1] - a[0]);
                const float  vb = b[0] + px * (b[1] - b[0]);
                s += level[t] * (va + fr * (vb - va));
            }
            noise = noise * 1664525u + 1013904223u;
            s += level[kS] * float(int32_t(noise)) * (1.f / 2147483648.f);
            out[i] = T->out_gain * gain * s;
            phase += 440.f / fs * std::exp2((midi - 69) / 12.f);
            if(phase >= 1) phase -= 1;
        }
    }
};
} // namespace ondes
