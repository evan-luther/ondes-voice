// Circuit model behind the O timbre, and the library's self-test (desktop only).
//
//   tube_model gen                               rewrite include/ondes/tube_tables.h
//   tube_model check                             self-test voice.h (make check)
//   tube_model probe F_HZ A_VOLTS [PER_CARRIER]  print stage levels for one note
//
// Run from the repository root.
//
// Reference model: stages 3-5 of ondes Martenot No. 169, from J. Najnudel, T. Helie,
// D. Roze, H. Boutin, "Simulation of an Ondes Martenot Circuit", IEEE TASLP, Table II:
// demodulator 6C5 with grid-leak detector R4 || C21 and plate load Cdem || Rp || Lp,
// preamplifier 6C5 with plate load Rp || Lp, power amplifier 2A3 loaded by a 1.5 kOhm
// diffuseur, cathodes Rk || Ck, 1:3 interstage transformers (ideal, as in the paper),
// triodes by the enhanced Koren model. The oscillators are ideal sines at F ~ 80 kHz and
// F - f: the paper measures 0.03 % H2 on them and makes the same simplification.
//
// The oscillator amplitude at the demodulator input is not given in the paper (its
// plugin exposes it as a "harmonics" control). kOscVolts = 1.1 V reproduces the paper's
// Fig. 9b-c output levels at ~1.49 kHz: `host probe 1486 1.1` gives stage 4 ~9.8 Vpp
// and stage 5 ~74 Vpp of audio (the figure: ~9 and ~75 Vpp between carrier bands).
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <string_view>
#include <utility>
#include <vector>

#include "ondes/voice.h"

namespace {

struct Triode { double mu, ex, kg, kp, kvb, vct, va, rgk; };
const Triode k6C5 = {20, 1.5, 2837, 138, 89, 0.8, 0.33, 1300};  // Table II
const Triode k2A3 = {4.3, 1.5, 1685, 43, 102, -1.2, 0.33, 1300};

struct TubeI { double ip, gm, gp, ig, gg; };  // plate current, d/dvgk, d/dvpk; grid current, d/dvgk

TubeI tube(const Triode& t, double vgk, double vpk)
{
    TubeI r{};
    if(vgk > t.va) { r.ig = (vgk - t.va) / t.rgk; r.gg = 1 / t.rgk; }
    if(vpk <= 0) return r;
    double s   = std::sqrt(t.kvb + vpk * vpk);
    double x   = t.kp * (1 / t.mu + (vgk + t.vct) / s);
    double sp  = x > 40 ? x : std::log1p(std::exp(x));
    double sig = 1 / (1 + std::exp(-x));
    double e1  = vpk / t.kp * sp;
    if(e1 < 1e-30) return r;
    r.ip          = 2 * std::pow(e1, t.ex) / t.kg;
    double dip_de = t.ex * r.ip / e1;
    r.gm          = dip_de * vpk * sig / s;
    r.gp          = dip_de * (sp / t.kp - sig * (vgk + t.vct) * vpk * vpk / (s * s * s));
    return r;
}

constexpr int N = 7;

// Solve J x = b in place (partial pivoting); b is overwritten with x.
void solve(double J[N][N], double b[N])
{
    for(int c = 0; c < N; c++)
    {
        int p = c;
        for(int r = c + 1; r < N; r++)
            if(std::fabs(J[r][c]) > std::fabs(J[p][c])) p = r;
        for(int k = 0; k < N; k++) std::swap(J[c][k], J[p][k]);
        std::swap(b[c], b[p]);
        for(int r = c + 1; r < N; r++)
        {
            double m = J[r][c] / J[c][c];
            for(int k = c; k < N; k++) J[r][k] -= m * J[c][k];
            b[r] -= m * b[c];
        }
    }
    for(int c = N - 1; c >= 0; c--)
    {
        for(int k = c + 1; k < N; k++) b[c] -= J[c][k] * b[k];
        b[c] /= J[c][c];
    }
}

// Trapezoidal rule, Newton on z = {vc, vk3, u3, vk4, u4, vk5, u5}: vc across R4 || C21
// (input side +), vkN cathodes, uN = Vbias - vplate (the paper's Vout; u5 is across Rpw).
struct Circuit
{
    static constexpr double Vb3 = 100, Vb4 = 180, Vb5 = 230, Rk = 1e3, Ck = 0.277e-6,
                            Rk5 = 750, Ck5 = 10e-6, C21 = 200e-12, R4 = 1e6, Cdem = 7e-9,
                            Lp = 9, Rp = 4e3, Rpw = 1.5e3, rho = 3;
    double z[N]{};
    double i21 = 0, ik3 = 0, idem = 0, ik4 = 0, ik5 = 0, iL3 = 0, iL4 = 0;

    // DC operating point of a self-biased stage: vk = Rk * ip, u = Rload * ip.
    static void bias(const Triode& t, double vb, double rk, double rload, double& vk, double& u)
    {
        vk = 1, u = 0;
        for(int i = 0; i < 100; i++)
        {
            TubeI a = tube(t, -vk, vb - u - vk);
            double g = a.gm + a.gp, f1 = vk - rk * a.ip, f2 = u - rload * a.ip;
            double j11 = 1 + rk * g, j12 = rk * a.gp, j21 = rload * g, j22 = 1 + rload * a.gp;
            double d = j11 * j22 - j12 * j21;
            vk -= (f1 * j22 - f2 * j12) / d;
            u -= (j11 * f2 - j21 * f1) / d;
        }
    }
    Circuit()
    {
        double u;
        bias(k6C5, Vb3, Rk, 0, z[1], u);
        bias(k6C5, Vb4, Rk, 0, z[3], u);
        bias(k2A3, Vb5, Rk5, Rpw, z[5], z[6]);
        iL3 = z[1] / Rk;                    // inductors carry the DC plate currents
        iL4 = z[3] / Rk;
    }
    void step(double h, double vin)
    {
        const double G21 = 2 * C21 / h, Gk = 2 * Ck / h, Gk5 = 2 * Ck5 / h, Gd = 2 * Cdem / h,
                     GL = h / (2 * Lp);
        double x[N];
        for(int k = 0; k < N; k++) x[k] = z[k];
        for(int it = 0; it < 50; it++)
        {
            TubeI a = tube(k6C5, vin - x[0] - x[1], Vb3 - x[2] - x[1]);
            TubeI b = tube(k6C5, rho * x[2] - x[3], Vb4 - x[4] - x[3]);
            TubeI c = tube(k2A3, rho * x[4] - x[5], Vb5 - x[6] - x[5]);
            double r[N] = {
                G21 * (x[0] - z[0]) - i21 + x[0] / R4 - a.ig,
                Gk * (x[1] - z[1]) - ik3 + x[1] / Rk - a.ip - a.ig,
                Gd * (x[2] - z[2]) - idem + x[2] / Rp + iL3 + GL * (z[2] + x[2]) + rho * b.ig - a.ip,
                Gk * (x[3] - z[3]) - ik4 + x[3] / Rk - b.ip - b.ig,
                x[4] / Rp + iL4 + GL * (z[4] + x[4]) + rho * c.ig - b.ip,
                Gk5 * (x[5] - z[5]) - ik5 + x[5] / Rk5 - c.ip - c.ig,
                x[6] / Rpw - c.ip,
            };
            double J[N][N] = {
                {G21 + 1 / R4 + a.gg, a.gg},
                {a.gm + a.gg, Gk + 1 / Rk + a.gm + a.gp + a.gg, a.gp},
                {a.gm, a.gm + a.gp, Gd + 1 / Rp + GL + rho * rho * b.gg + a.gp, -rho * b.gg},
                {0, 0, -rho * (b.gm + b.gg), Gk + 1 / Rk + b.gm + b.gp + b.gg, b.gp},
                {0, 0, -rho * b.gm, b.gm + b.gp, 1 / Rp + GL + b.gp + rho * rho * c.gg, -rho * c.gg},
                {0, 0, 0, 0, -rho * (c.gm + c.gg), Gk5 + 1 / Rk5 + c.gm + c.gp + c.gg, c.gp},
                {0, 0, 0, 0, -rho * c.gm, c.gm + c.gp, 1 / Rpw + c.gp},
            };
            for(double& v : r) v = -v;
            solve(J, r);
            double m = 0;
            for(int k = 0; k < N; k++) { x[k] += r[k]; m = std::fmax(m, std::fabs(r[k])); }
            if(m < 1e-10) break;
        }
        i21  = G21 * (x[0] - z[0]) - i21;
        ik3  = Gk * (x[1] - z[1]) - ik3;
        idem = Gd * (x[2] - z[2]) - idem;
        ik4  = Gk * (x[3] - z[3]) - ik4;
        ik5  = Gk5 * (x[5] - z[5]) - ik5;
        iL3 += GL * (z[2] + x[2]);
        iL4 += GL * (z[4] + x[4]);
        for(int k = 0; k < N; k++) z[k] = x[k];
    }
};

struct Note
{
    std::vector<double> u[3];               // one coherently averaged period of u3, u4, u5
    double lo[3] = {1e9, 1e9, 1e9}, hi[3] = {-1e9, -1e9, -1e9};  // raw extremes incl. carrier
};

// Steady state for playing frequency f with oscillator amplitude A (volts per oscillator).
// The carrier is the multiple of f nearest to 80 kHz, so one period of f holds whole
// carrier cycles and the harmonic analysis has no carrier leakage.
Note simulate(double f, double A, int per_carrier = 64)
{
    const int    Nc     = int(std::lround(80e3 / f));
    const double F      = Nc * f;
    const int    M      = per_carrier * Nc;
    const double h      = 1 / (f * M);
    const long   settle = long(std::ceil(0.08 * f)) * M;  // > 10 x Rk5 Ck5
    const int    K      = int(std::ceil(0.02 * f));
    Circuit c;
    Note    n;
    for(auto& v : n.u) v.assign(M, 0);
    for(long i = 0; i < settle + long(K) * M; i++)
    {
        double t = double(i + 1) * h;
        c.step(h, A * (std::cos(2 * M_PI * F * t) + std::cos(2 * M_PI * (F - f) * t)));
        if(i < settle) continue;
        for(int s = 0; s < 3; s++)
        {
            double v = c.z[2 + 2 * s];
            n.u[s][(i - settle) % M] += v / K;
            n.lo[s] = std::fmin(n.lo[s], v);
            n.hi[s] = std::fmax(n.hi[s], v);
        }
    }
    return n;
}

// Cosine/sine coefficients of harmonic n of one period.
void harmonic(const std::vector<double>& x, int n, double& a, double& b)
{
    const int M = int(x.size());
    double cr = 1, ci = 0, wr = std::cos(2 * M_PI * n / M), wi = std::sin(2 * M_PI * n / M);
    a = b = 0;
    for(int k = 0; k < M; k++)
    {
        a += x[k] * cr;
        b += x[k] * ci;
        double t = cr * wr - ci * wi;
        ci       = cr * wi + ci * wr;
        cr       = t;
    }
    a *= 2.0 / M;
    b *= 2.0 / M;
}

constexpr int    kFirstMidi = 23, kStep = 2, kTables = 45;  // B0 .. D#8 by whole tones; A4 = 23
constexpr double kOscVolts  = 1.1;
constexpr double kBandHz    = 20000;
constexpr int    kMaxHarm   = 64;  // gen reports the largest dropped harmonic (all below -70 dB)

double midi_hz(double m) { return 440 * std::pow(2.0, (m - 69) / 12); }

int gen()
{
    std::vector<std::vector<double>> ab(kTables);  // a1, b1, a2, b2, ... per table
    for(int j = 0; j < kTables; j++)
    {
        double f  = midi_hz(kFirstMidi + kStep * j);
        Note   n  = simulate(f, kOscVolts);
        int    nh = int(kBandHz / f);
        double top = 0;
        for(int k = 1; k <= nh; k++)
        {
            double a, b;
            harmonic(n.u[2], k, a, b);
            if(k > kMaxHarm) { top = std::fmax(top, std::hypot(a, b)); continue; }
            ab[j].push_back(a);
            ab[j].push_back(b);
        }
        double h1 = std::hypot(ab[j][0], ab[j][1]);
        std::fprintf(stderr, "table %2d %7.1f Hz %3zu harmonics  H1 %6.2f V  largest dropped %6.1f dB\n",
                     j, f, ab[j].size() / 2, h1, 20 * std::log10(top / h1 + 1e-12));
    }
    // Scale so the A4 table spans 2 peak to peak, like a unit sine.
    const std::vector<double>& r = ab[(69 - kFirstMidi) / kStep];
    double lo = 1e9, hi = -1e9;
    for(int k = 0; k < 4096; k++)
    {
        double x = 0;
        for(size_t n = 0; n < r.size() / 2; n++)
        {
            double w = 2 * M_PI * double(n + 1) * k / 4096;
            x += r[2 * n] * std::cos(w) + r[2 * n + 1] * std::sin(w);
        }
        lo = std::fmin(lo, x);
        hi = std::fmax(hi, x);
    }
    const double scale = 2 / (hi - lo);

    FILE* o = std::fopen("include/ondes/tube_tables.h", "w");
    if(!o) return 1;
    std::fprintf(o,
                 "// Generated by `tube_model gen` from the circuit model in tools/tube_model.cpp. Do not edit.\n"
                 "// O voice: steady-state diffuseur voltage of ondes No. 169 (stages 3-5, oscillators\n"
                 "// %.2f V each) at whole-tone table pitches; harmonics below %.0f Hz; the A4 table spans 2.\n"
                 "#pragma once\n#include <cstdint>\n\nnamespace tube\n{\n"
                 "constexpr int kFirstMidi = %d, kStep = %d, kTables = %d;\n"
                 "// First harmonic of table j is kHarm[kStart[j]]; harmonics 1, 2, ... follow.\n"
                 "constexpr uint16_t kStart[kTables + 1] = {",
                 kOscVolts, kBandHz, kFirstMidi, kStep, kTables);
    size_t start = 0;
    for(int j = 0; j <= kTables; j++)
    {
        std::fprintf(o, "%s%zu", j ? ", " : "", start);
        if(j < kTables) start += ab[j].size() / 2;
    }
    std::fprintf(o, "};\n// {cosine, sine} coefficients.\nconstexpr float kHarm[][2] = {\n");
    for(const auto& t : ab)
        for(size_t n = 0; n < t.size(); n += 2)
            std::fprintf(o, "{%.6g, %.6g},\n", scale * t[n], scale * t[n + 1]);
    std::fprintf(o, "};\n} // namespace tube\n");
    std::fclose(o);
    std::fprintf(stderr, "wrote include/ondes/tube_tables.h: %zu harmonics\n", start);
    return 0;
}

int probe(double f, double A, int pc)
{
    Note n = simulate(f, A, pc);
    std::printf("f=%.1f A=%.3f pc=%d\n", f, A, pc);
    for(int s = 0; s < 3; s++)
    {
        double lo = 1e9, hi = -1e9;
        for(double v : n.u[s]) { lo = std::fmin(lo, v); hi = std::fmax(hi, v); }
        double a1, b1;
        harmonic(n.u[s], 1, a1, b1);
        double h1 = std::hypot(a1, b1);
        std::printf("  stage%d raw [%7.2f, %7.2f] audio [%7.2f, %7.2f]  H1 %.3f V, H2..H10 dB:",
                    s + 3, n.lo[s], n.hi[s], lo, hi, h1);
        for(int k = 2; k <= 10; k++)
        {
            double a, b;
            harmonic(n.u[s], k, a, b);
            std::printf(" %.1f", 20 * std::log10(std::hypot(a, b) / h1 + 1e-12));
        }
        std::printf("\n");
    }
    return 0;
}

// ---- check: self-test of voice.h against its specs and against the circuit model ----

ondes::Tables T;  // 15 MB
ondes::Fft    F;
constexpr int kL = ondes::kLen;  // analysis length; pitch P puts harmonic k on bin k * P

double bin_hz(int P) { return 48000.0 * P / kL; }

// Hold the bin-centred pitch P with the given timbres; leave the spectrum of kL samples
// (Hann-windowed or not) in F: bin m is F.re[m] + i F.im[m].
void analyse(unsigned mask, int P, bool hann)
{
    ondes::Voice v;
    v.T              = &T;
    v.gain           = 1;
    const float midi = float(69 + 12 * std::log2(bin_hz(P) / 440));
    v.midi           = midi;
    std::vector<float> x(4800 + kL);  // 0.1 s for the key ramps, then the window
    for(size_t i = 0; i < x.size(); i += 64) v.Render(&x[i], 64, midi, 1, mask);
    for(int n = 0; n < kL; n++)
    {
        F.re[n] = x[4800 + n] * (hann ? 0.5f - 0.5f * std::cos(2 * float(M_PI) * n / kL) : 1.f);
        F.im[n] = 0;
    }
    F.Inverse(kL);
}

std::complex<double> bin(int m) { return {F.re[m], F.im[m]}; }

// Harmonic k relative to the fundamental, independent of time shift.
std::complex<double> rel(std::complex<double> hk, std::complex<double> h1, int k)
{
    return hk * std::pow(std::conj(h1) / std::abs(h1), k) / std::abs(h1);
}

int check()
{
    int  fails  = 0;
    auto expect = [&](bool ok, const char* what, double v) {
        std::printf("%s %-58s %9.3f\n", ok ? "ok  " : "FAIL", what, v);
        fails += !ok;
    };

    // Band-limiting and pitch: every harmonic of a bin-centred pitch sits within +-2 bins
    // under a Hann window, so aliasing, interpolation images or a wrong pitch show up as
    // energy between the harmonics.
    ondes::Build(T);
    F.Twiddles();
    const char* names = "O8CGN";
    for(int t = 0; t < ondes::kWaves; t++)
        for(int P : {11, 89, 357, 1250})
        {
            analyse(1u << t, P, true);
            double total = 0, harm = 0, fund = 0, other = 0;
            for(int b = 3; b < kL / 2; b++) total += std::norm(bin(b));
            for(int k = P; k + 2 < kL / 2; k += P)
            {
                double e = 0;
                for(int b = k - 2; b <= k + 2; b++) e += std::norm(bin(b));
                harm += e;
                (k == P ? fund : other) = std::fmax(k == P ? fund : other, e);
            }
            char what[64];
            std::snprintf(what, sizeof what, "%c at %6.1f Hz: energy off harmonics (dB)", names[t], bin_hz(P));
            const double off = 10 * std::log10((total - harm) / total);
            expect(off < -70, what, off);
            if(t == ondes::kO) expect(fund > other, "O fundamental is its strongest partial", 0);
        }

    // O between table pitches against the circuit model run at that exact pitch: the
    // waveform error (all harmonics, amplitude and phase) relative to the fundamental.
    for(int P : {25, 89, 357, 1250})
    {
        const double f = bin_hz(P);
        analyse(1u << ondes::kO, P, false);
        Note   ref = simulate(f, kOscVolts, 32);
        double a1, b1, e2 = 0;
        harmonic(ref.u[2], 1, a1, b1);
        for(int k = 2; k <= std::min(kMaxHarm, int(kBandHz / f)); k++)
        {
            double a, b;
            harmonic(ref.u[2], k, a, b);
            // inverse-transform convention: a cos + b sin has bin a + ib
            e2 += std::norm(rel(bin(k * P), bin(P), k) - rel({a, b}, {a1, b1}, k));
        }
        char what[64];
        std::snprintf(what, sizeof what, "O at %6.1f Hz vs circuit: waveform error (dB re H1)", f);
        expect(10 * std::log10(e2) < -30, what, 10 * std::log10(e2));
    }
    std::printf(fails ? "%d FAILED\n" : "all passed\n", fails);
    return fails != 0;
}

} // namespace

int main(int argc, char** argv)
{
    std::string_view cmd = argc > 1 ? argv[1] : "";
    if(cmd == "gen") return gen();
    if(cmd == "check") return check();
    if(cmd == "probe" && argc >= 4)
        return probe(std::atof(argv[2]), std::atof(argv[3]), argc > 4 ? std::atoi(argv[4]) : 64);
    std::fprintf(stderr, "usage: tube_model gen | tube_model check | tube_model probe F_HZ A_VOLTS [PER_CARRIER]\n");
    return 2;
}
