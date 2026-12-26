// TUBE EQ 1A - a passive program equalizer with a tube make-up stage for the MPC, by lolfireball.
//
// SPDX-License-Identifier: AGPL-3.0-only
//
// Built on ASP Pullteq P-A1 1.1.0 by ClouDSP (https://github.com/cloudsp-audio/asp-pullteq-pa1). The
// circuit model and the oversampling filters are ClouDSP's, in src/devices, src/dsp and src/components.
//
// Signal flow, for each side on its own:
//   in -> 2x up -> [ passive network (all the knobs) -> tube amplifier -> output transformer ] -> 2x down -> out

#include "mpc_plugin.h"

#include "SampleChecks.h"
#include "devices/pullteq-pa1/PullteqPa1.h"
#include "dsp/oversampling/FrameHalfband.h"
#include "hiir/coef/C2x.h"

#include <algorithm>
#include <array>
#include <cmath>

namespace {

namespace asp = analog::pullteq_pa1;
using Oversampling = hiir::coef::C2x125;   // 2x, 125 dB. Up and down together delay by whole samples

// The order is permanent once a project uses the plugin. New parameters go at the end.
enum ParamIndex
{
    kBandwidth = 0,  // high boost: 0 sharp, 10 broad. First because the MPC pokes parameter 0 on every load
    kLowBoost,       // 0 to 10, at Low Freq
    kLowAtten,       // 0 to 10, at Low Freq. With Low Boost at once: the well known dip above the bass
    kLowFreq,        // 20, 30, 60, 100 Hz
    kHighBoost,      // 0 to 10, at High Freq
    kHighFreq,       // 3, 4, 5, 8, 10, 12, 16 kHz
    kHighAtten,      // 0 to 10, a shelf above Atten Sel
    kAttenSel,       // 5, 10, 20 kHz
    kEqIn,           // Out: every boost and cut at zero, the tubes stay in the path
    kNumParams
};

} // namespace

class TUBEEQ1A : public mpc::Plugin
{
public:
    TUBEEQ1A() : mpc::Plugin(makeInfo())
    {
        addParam(mpc::floatParam ("bandwidth",  "Bandwidth",  0.0f, 10.0f, 0.0f, "", 1));
        addParam(mpc::floatParam ("low_boost",  "Low Boost",  0.0f, 10.0f, 0.0f, "", 1));
        addParam(mpc::floatParam ("low_atten",  "Low Atten",  0.0f, 10.0f, 0.0f, "", 1));
        addParam(mpc::choiceParam("low_freq",   "Low Freq",   {"20 Hz", "30 Hz", "60 Hz", "100 Hz"}, 1));
        addParam(mpc::floatParam ("high_boost", "High Boost", 0.0f, 10.0f, 0.0f, "", 1));
        addParam(mpc::choiceParam("high_freq",  "High Freq",  {"3 kHz", "4 kHz", "5 kHz", "8 kHz", "10 kHz", "12 kHz", "16 kHz"}, 3));
        addParam(mpc::floatParam ("high_atten", "High Atten", 0.0f, 10.0f, 0.0f, "", 1));
        addParam(mpc::choiceParam("atten_sel",  "Atten Sel",  {"5 kHz", "10 kHz", "20 kHz"}, 1));
        addParam(mpc::choiceParam("eq_in",      "EQ In",      {"Out", "In"}, 1));
        if (numParams() != kNumParams) mpc::log("TUBE EQ 1A: parameter count mismatch");
    }

    void prepare(double sampleRate, int) override
    {
        ready_ = std::isfinite(sampleRate) && sampleRate >= kLowestSampleRate;
        if (!ready_) return;
        halfband_.setCoefficients(Oversampling::X2::_coef_list.data());
        halfband_.clear();
        pushParameters();
        equalizer_.prepare(sampleRate * kFactor);
    }

    void reset() override
    {
        if (!ready_) return;
        pushParameters();
        halfband_.clear();
        equalizer_.reset();
    }

    void process(mpc::ProcessContext& ctx) override
    {
        if (ctx.numOutputs < kChannels) return;
        for (int ch = 0; ch < kChannels; ++ch)   // usually the same buffers, then nothing to copy
        {
            const float* in = ctx.inputs != nullptr && ch < ctx.numInputs ? ctx.inputs[ch] : nullptr;
            if (in == nullptr) std::fill_n(ctx.outputs[ch], ctx.numFrames, 0.0f);
            else if (in != ctx.outputs[ch]) std::copy_n(in, ctx.numFrames, ctx.outputs[ch]);
        }
        if (!ready_) return;

        pushParameters();
        for (int start = 0; start < ctx.numFrames; start += kChunk)
            processChunk(ctx.outputs[0] + start, ctx.outputs[1] + start, std::min(kChunk, ctx.numFrames - start));
    }

private:
    static constexpr int kChannels = 2;
    static constexpr int kFactor = 2;                                  // oversampling
    static constexpr int kChunk = asp::PullteqPa1::maxRunSamples / kFactor;   // whole control intervals
    static constexpr double kLowestSampleRate = 1000.0;                // below, the audio passes unchanged
    // What is left in silence is dropped below these. The first is far below the last digit of an
    // output sample; the transformer's slow state comes no closer than its rounding.
    static constexpr double kNetworkSilence = 1.0e-15;                 // -300 dBFS
    static constexpr double kSilence = 1.0e-12;                        // -240 dBFS

    static mpc::PluginInfo makeInfo()
    {
        mpc::PluginInfo info;
        info.name           = "TUBE EQ 1A";
        info.vendor         = "lolfireball";                   // == plugin.json "manufacturer"
        info.uniqueId       = MPC_FOURCC('L', 'H', 'E', '1');  // == plugin.json "uid"
        info.version        = 1000;
        info.isInstrument   = false;
        info.numInputs      = kChannels;
        info.numOutputs     = kChannels;
        info.latencySamples = Oversampling::_delay;
        info.tailSamples    = 0;   // the bass circuit and the transformer ring out for a moment
        return info;
    }

    void pushParameters() noexcept
    {
        std::array<float, kNumParams> values;
        for (int i = 0; i < kNumParams; ++i) values[(size_t)i] = getNormalised(i);
        if (values == pushed_) return;
        pushed_ = values;
        // A dial that a broken project or host sets to NaN stays where it was, as in the original.
        const auto turn = [&](asp::Dial dial, int param) {
            if (const double value = get(param); std::isfinite(value)) panel_.dials[dial] = value;
        };
        turn(asp::bandwidthDial, kBandwidth);
        turn(asp::lfBoostDial,   kLowBoost);
        turn(asp::lfAttenDial,   kLowAtten);
        turn(asp::hfBoostDial,   kHighBoost);
        turn(asp::hfAttenDial,   kHighAtten);
        panel_.lfPosition      = getInt(kLowFreq);
        panel_.hfBoostPosition = getInt(kHighFreq);
        panel_.hfAttenPosition = getInt(kAttenSel);
        panel_.keyIn           = getBool(kEqIn);
        equalizer_.setPanel(panel_);
    }

    void processChunk(float* left, float* right, int count) noexcept
    {
        analog::math::FloatQuad frames[kChunk];   // two frames of the 2x signal each
        const float scale = (float)equalizer_.outputScale();
        if (isSilent(left, right, count) && halfband_.restUp((float)kNetworkSilence)
            && equalizer_.restNetwork(kNetworkSilence))
        {
            // Only the transformer still moves, for some seconds.
            if (equalizer_.restAmp(kSilence) && halfband_.restDown((float)kSilence / std::abs(scale)))
            {
                std::fill_n(left, count, 0.0f);   // -0.0 too
                std::fill_n(right, count, 0.0f);
                return;
            }
            equalizer_.processSilence(frames, kFactor * count);
        }
        else
        {
            // A broken sample (NaN, or absurdly large) would stay in the filters for ever.
            zeroBrokenSamples(left, right, count);
            halfband_.up(left, right, frames, count);
            equalizer_.process(frames, frames, kFactor * count);
        }
        halfband_.down(frames, left, right, count, scale);
        if (equalizer_.isFinite()) return;
        halfband_.clear();
        equalizer_.reset();
        std::fill_n(left, count, 0.0f);
        std::fill_n(right, count, 0.0f);
    }

    asp::PullteqPa1 equalizer_;
    analog::shared::FrameHalfband<Oversampling::X2::_nbr_coef> halfband_;
    std::array<float, kNumParams> pushed_ = {-1.0f};   // normalised values the equalizer has
    asp::PanelSettings panel_;                         // the same as dials and positions
    bool ready_ = false;
};

MPC_PLUGIN_ENTRY(TUBEEQ1A)
