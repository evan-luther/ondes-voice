// Minimal Daisy Seed instrument: a knob plays the pitch, a second knob the intensity, six
// switches select the timbres. Audio out on the Seed's left and right outputs.
//
//   A0  pitch knob (10 k pot between 3V3 and AGND)    C2 to C7
//   A1  intensity knob (same)
//   D1-D6  switches to GND for O 8 C G N S (internal pull-ups)
#include "daisy_seed.h"
#include "ondes/voice.h"

using namespace daisy;

namespace
{
DaisySeed     hw;
ondes::Tables DSY_SDRAM_BSS tables;  // 15 MB
ondes::Voice  voice;
GPIO          keys[6];
float         pitch_knob;

void Audio(AudioHandle::InputBuffer, AudioHandle::OutputBuffer out, size_t n)
{
    unsigned mask = 0;
    for(int t = 0; t < 6; t++) mask |= unsigned(!keys[t].Read()) << t;
    pitch_knob += 0.05f * (hw.adc.GetFloat(0) - pitch_knob);  // smooth the pot's jitter
    const float gain = hw.adc.GetFloat(1);
    voice.Render(out[0], int(n), 36 + 60 * pitch_knob, gain * gain, mask);
    std::copy(out[0], out[0] + n, out[1]);
}
} // namespace

int main()
{
    hw.Init();
    hw.SetAudioBlockSize(48);
    hw.SetAudioSampleRate(SaiHandle::Config::SampleRate::SAI_48KHZ);
    constexpr Pin kKeyPins[6] = {seed::D1, seed::D2, seed::D3, seed::D4, seed::D5, seed::D6};
    for(int t = 0; t < 6; t++) keys[t].Init(kKeyPins[t], GPIO::Mode::INPUT, GPIO::Pull::PULLUP);
    AdcChannelConfig knobs[2];
    knobs[0].InitSingle(seed::A0);
    knobs[1].InitSingle(seed::A1);
    hw.adc.Init(knobs, 2);
    hw.adc.Start();
    ondes::Build(tables);  // about a second
    voice.T  = &tables;
    voice.fs = hw.AudioSampleRate();
    hw.StartAudio(Audio);
    for(;;) {}
}
