// sin, cos and tan over intervals: extrema and poles are located through a certified enclosure of 2x/pi, so the
// result must contain the function at every real point, including far from the origin where a rounded 2*pi or a
// float-precision reduction picks the wrong quarter-turn. Witnesses for heal-research/pappus#10 and double analogues.
#include "pappus/interval/interval.hpp"
#include <catch2/catch_all.hpp>
#include <array>
#include <cmath>
#include <limits>
#include <type_traits>
#include <random>

namespace {

using F = pappus::interval<float>;
using D = pappus::interval<double>;
using WF = eve::wide<float>;
using WD = eve::wide<double>;
using WFI = pappus::interval<WF>;
using WDI = pappus::interval<WD>;

constexpr double inf = std::numeric_limits<double>::infinity();
constexpr float finf = std::numeric_limits<float>::infinity();

template<typename W, typename S>
pappus::interval<W> lanes(std::array<S, W::size()> const& lo, std::array<S, W::size()> const& hi)
{
    return pappus::interval<W> { W { [&](auto i, auto) { return lo[i]; } }, W { [&](auto i, auto) { return hi[i]; } } };
}

template<typename W, typename S>
pappus::interval<W> broadcast(pappus::interval<S> const& x) { return pappus::interval<W> { W(x.inf()), W(x.sup()) }; }

// Lane `lane` of a packed result against the scalar one. Float results are bit-identical (both evaluate eve's double
// kernels); double results come from different eve kernels (scalar vs packed) that differ by a few ulps, so only
// the structure (exact +-1, infinities, bounds up to 1e-12 relative) must agree.
template<typename WI, typename SI>
void same_lane(WI const& w, std::size_t lane, SI const& s)
{
    auto const close = [](auto x, auto y) {
        if constexpr (std::is_same_v<decltype(x), float>) return x == y;
        else return x == y || std::abs(x - y) <= 1e-12 * std::fmax(1.0, std::abs(y));
    };
    CHECK(close(w.inf().get(lane), s.inf()));
    CHECK(close(w.sup().get(lane), s.sup()));
}

// Adjacent doubles around critical points with a huge index (2*pi*k with a rounded 2*pi drifts by ~0.3 ulp per
// period, enough to move both endpoints into one quarter-turn). Real values checked against 80-digit pi.
//   cos has its maximum (k even) at k*pi; sin has its extremum at (k+1/2)*pi: maximum for k even, minimum for k odd.
struct Straddle { double a, b; };
constexpr Straddle cos_max_a { 4048083562.368528, 4048083562.3685284 };   // k = 1288545018
constexpr Straddle cos_max_b { 3567344029.473076, 3567344029.4730763 };   // k = 1135520872
constexpr Straddle sin_min   { 6981737300.539958, 6981737300.539959 };    // k = 2222356005 (odd)
constexpr Straddle sin_max   { 8554089001.583313, 8554089001.583314 };    // k = 2722851096 (even)

} // namespace

TEST_CASE("sin and cos enclose interior points of float intervals at large arguments (issue 10)", "[IA][trig]")
{
    // sin(42961610) = -0.560451569952406725..., and 42961610 lies between the floats 42961608 and 42961612
    F const s(42961608.F, 42961612.F);
    CHECK(s.sin().inf() <= -0.560451569952406725);
    CHECK(s.sin().sup() >= -0.5198);
    // cos(6772500.875) = 0.998523575507823648..., between the floats 6772500.5 and 6772501
    F const c(6772500.5F, 6772501.F);
    CHECK(c.cos().sup() >= 0.998523575507823648);

    auto const ws = broadcast<WF>(s).sin();
    auto const wc = broadcast<WF>(c).cos();
    for (std::size_t lane = 0; lane < WF::size(); ++lane) {
        same_lane(ws, lane, s.sin());
        same_lane(wc, lane, c.cos());
    }
}

TEST_CASE("sin and cos reach the extremum exactly when a critical point may lie inside", "[IA][trig]")
{
    // sin: maximum at pi/2 = 1.5708, minimum at 3 pi/2 = 4.7124; cos: maximum at 0 and 2 pi, minimum at pi
    CHECK(D(1.5, 1.6).sin().sup() == 1.0);
    CHECK(D(1.0, 1.5).sin().sup() < 1.0);
    CHECK(D(4.7, 4.72).sin().inf() == -1.0);
    CHECK(D(4.0, 4.7).sin().inf() > -1.0);
    CHECK(D(-0.1, 0.1).cos().sup() == 1.0);
    CHECK(D(0.1, 3.0).cos().sup() < 1.0);
    CHECK(D(3.1, 3.2).cos().inf() == -1.0);
    CHECK(D(0.1, 3.1).cos().inf() > -1.0);
    CHECK(D(6283.1, 6283.2).cos().sup() == 1.0);   // 2000 pi
    CHECK(D(6283.2, 6283.3).cos().sup() < 1.0);
    // negative arguments: mirror images
    CHECK(D(-1.6, -1.5).sin().inf() == -1.0);
    CHECK(D(-1.5, -1.0).sin().inf() > -1.0);
    CHECK(D(-4.72, -4.7).sin().sup() == 1.0);
    CHECK(D(-6283.2, -6283.1).cos().sup() == 1.0);
    CHECK(D(-3.2, -3.1).cos().inf() == -1.0);
    // The true pi/2 lies between the nearest double and its successor; uncertainty must remain conservative.
    CHECK(D(0.0, pappus::fp::half_pi_v<double>).sin().sup() == 1.0);
    CHECK(D(pappus::fp::half_pi_v<double>, 2.0).sin().sup() == 1.0);
}

TEST_CASE("sin and cos of one or more full periods are the whole range", "[IA][trig]")
{
    CHECK(D(0.3, 7.0).sin() == D(-1.0, 1.0));
    CHECK(D(-10.0, 10.0).cos() == D(-1.0, 1.0));
    CHECK(D(1e9, 1e9 + 6.3).sin() == D(-1.0, 1.0));
    CHECK(D(-1e9 - 6.3, -1e9).cos() == D(-1.0, 1.0));
    // float: far from the origin and across a period (spacing of floats 2^25 is 4)
    CHECK(F(30000000.F, 30000008.F).sin() == F(-1.F, 1.F));
    CHECK(F(-30000008.F, -30000000.F).cos() == F(-1.F, 1.F));
    CHECK(F(0.F, 6.3F).sin() == F(-1.F, 1.F));
    CHECK(F(-6.3F, 0.F).cos() == F(-1.F, 1.F));
    CHECK(F(-pappus::fp::pi_v<float>, pappus::fp::pi_v<float>).sin() == F(-1.F, 1.F));
    // an interval wider than pi but narrower than a period holds exactly one extremum of each kind
    CHECK(F(0.1F, 3.5F).sin().sup() == 1.F);
    CHECK(F(0.1F, 3.5F).sin().inf() > -1.F);
    CHECK(F(0.1F, 3.5F).cos().inf() == -1.F);
    CHECK(F(0.1F, 3.5F).cos().sup() < 1.F);
}

TEST_CASE("double endpoints just either side of a distant critical point", "[IA][trig]")
{
    D const review_case(3677390083213600.5, 3677390083213601.5);
    CHECK(review_case.cos().sup() == 1.0);
    CHECK(D(-review_case.sup(), -review_case.inf()).cos().sup() == 1.0);
    auto const packed_review = broadcast<WD>(review_case).cos();
    for (std::size_t lane = 0; lane < WD::size(); ++lane) {
        CHECK(packed_review.sup().get(lane) == 1.0);
    }
    // The old reduction (fmod by the rounded 2*pi) put both endpoints in one quarter-turn and returned the
    // monotone enclosure, missing the extremum +-1 that lies strictly between them.
    CHECK(D(cos_max_a.a, cos_max_a.b).cos().sup() == 1.0);
    CHECK(D(cos_max_b.a, cos_max_b.b).cos().sup() == 1.0);
    CHECK(D(sin_max.a, sin_max.b).sin().sup() == 1.0);
    CHECK(D(sin_min.a, sin_min.b).sin().inf() == -1.0);
    // the mirrored negative intervals
    CHECK(D(-cos_max_a.b, -cos_max_a.a).cos().sup() == 1.0);
    CHECK(D(-sin_max.b, -sin_max.a).sin().inf() == -1.0);
    CHECK(D(-sin_min.b, -sin_min.a).sin().sup() == 1.0);
    // and the packed lanes
    for (auto const& s : { cos_max_a, cos_max_b }) {
        D const x(s.a, s.b);
        auto const w = broadcast<WD>(x).cos();
        for (std::size_t lane = 0; lane < WD::size(); ++lane) same_lane(w, lane, x.cos());
    }
    for (auto const& s : { sin_max, sin_min }) {
        D const x(s.a, s.b);
        auto const w = broadcast<WD>(x).sin();
        for (std::size_t lane = 0; lane < WD::size(); ++lane) same_lane(w, lane, x.sin());
    }
}

TEST_CASE("sin and cos of non-finite, huge and empty arguments", "[IA][trig]")
{
    CHECK(D(-inf, 5.0).sin() == D(-1.0, 1.0));
    CHECK(D(5.0, inf).cos() == D(-1.0, 1.0));
    CHECK(D(-inf, inf).sin() == D(-1.0, 1.0));
    CHECK(F(-finf, 5.F).sin() == F(-1.F, 1.F));
    CHECK(F(2.F, finf).cos() == F(-1.F, 1.F));
    // past 2^52 quarter-turns an index can no longer be resolved: sound whole range
    CHECK(D(1e300).sin() == D(-1.0, 1.0));
    CHECK(D(-1e300).cos() == D(-1.0, 1.0));
    CHECK(F(1e20F).sin() == F(-1.F, 1.F));
    CHECK(F(-3e30F, std::nextafter(-3e30F, 0.F)).cos() == F(-1.F, 1.F));
    CHECK(D(std::numeric_limits<double>::max()).cos() == D(-1.0, 1.0));
    CHECK(D::empty().sin().is_empty());
    CHECK(D::empty().cos().is_empty());
    CHECK(F::empty().sin().is_empty());
    CHECK(D::zero().sin() == D::zero());
    CHECK(D::zero().cos().sup() == 1.0);
    CHECK(D::zero().cos().inf() > 0.999999999);
    CHECK(D(std::numeric_limits<double>::denorm_min()).sin().inf() < 1e-300);

    // packed: empty, infinite and finite lanes side by side
    auto const nan = std::numeric_limits<double>::quiet_NaN();
    std::array<double, WD::size()> lo {}, hi {};
    for (std::size_t i = 0; i < WD::size(); ++i) { lo[i] = 0.1; hi[i] = 1.2; }
    lo[0] = nan; hi[0] = nan;
    if constexpr (WD::size() > 1) { lo[1] = -inf; hi[1] = inf; }
    if constexpr (WD::size() > 2) { lo[2] = 1e300; hi[2] = 1e300; }
    auto const x = lanes<WD>(lo, hi);
    for (auto const& r : { x.sin(), x.cos() }) {
        CHECK(std::isnan(r.inf().get(0)));
        CHECK(std::isnan(r.sup().get(0)));
        if constexpr (WD::size() > 1) { CHECK(r.inf().get(1) == -1.0); CHECK(r.sup().get(1) == 1.0); }
        if constexpr (WD::size() > 2) { CHECK(r.inf().get(2) == -1.0); CHECK(r.sup().get(2) == 1.0); }
    }
    if constexpr (WD::size() > 3) {
        D const s(0.1, 1.2);
        same_lane(x.sin(), 3, s.sin());
        same_lane(x.cos(), 3, s.cos());
    }
}

TEST_CASE("tan reports a pole exactly when one may lie inside", "[IA][trig]")
{
    D const whole(-inf, inf);
    // poles at +-pi/2, +-3pi/2
    CHECK(D(1.5, 1.6).tan() == whole);
    CHECK(D(-1.6, -1.5).tan() == whole);
    CHECK(D(4.7, 4.72).tan() == whole);
    CHECK(D(pappus::fp::half_pi_v<double>).tan() == whole);
    CHECK(D(1.6, 3.1).tan() != whole);
    CHECK(D(1.6, 3.1).tan().contains(std::tan(2.0)));
    CHECK(D(-1.5, 1.5).tan() != whole);
    CHECK(D(-inf, 0.0).tan() == whole);
    CHECK(D(0.0, inf).tan() == whole);
    CHECK(D(1e300).tan() == whole);
    CHECK(D::empty().tan().is_empty());
    // distant poles: adjacent doubles around (k+1/2)*pi
    CHECK(D(sin_min.a, sin_min.b).tan() == whole);
    CHECK(D(sin_max.a, sin_max.b).tan() == whole);
    CHECK(D(-sin_max.b, -sin_max.a).tan() == whole);
    // float: the float nearest pi/2 is 1.57079637, the pole lies between it and its lower neighbour
    CHECK(F(1.57079625F, 1.57079637F).tan() == F(-finf, finf));
    CHECK(F(1.F, 1.5F).tan() != F(-finf, finf));
    CHECK(F(1.F, 1.5F).tan().contains(std::tan(1.2F)));
    CHECK(F(42961608.F, 42961612.F).tan() == F(-finf, finf));   // wider than pi
    CHECK(F(-finf, 1.F).tan() == F(-finf, finf));

    // packed lanes share the predicate
    std::array<double, WD::size()> lo {}, hi {};
    for (std::size_t i = 0; i < WD::size(); ++i) { lo[i] = 0.1; hi[i] = 1.2; }
    lo[0] = 1.5; hi[0] = 1.6;
    if constexpr (WD::size() > 1) { lo[1] = sin_min.a; hi[1] = sin_min.b; }
    if constexpr (WD::size() > 2) { lo[2] = -inf; hi[2] = 0.0; }
    auto const r = lanes<WD>(lo, hi).tan();
    CHECK(r.inf().get(0) == -inf); CHECK(r.sup().get(0) == inf);
    if constexpr (WD::size() > 1) { CHECK(r.inf().get(1) == -inf); CHECK(r.sup().get(1) == inf); }
    if constexpr (WD::size() > 2) { CHECK(r.inf().get(2) == -inf); CHECK(r.sup().get(2) == inf); }
    if constexpr (WD::size() > 3) {
        D const s(0.1, 1.2);
        same_lane(r, 3, s.tan());
    }
}

TEST_CASE("sin, cos and tan enclose sampled values of random intervals", "[IA][trig]")
{
    std::mt19937_64 rng(11);
    std::uniform_real_distribution<double> unit(0.0, 1.0);
    std::uniform_real_distribution<double> small(-30.0, 30.0);
    std::uniform_real_distribution<double> large(-3e9, 3e9);
    for (int round = 0; round < 3000; ++round) {
        double const lo = (rng() & 1U) ? small(rng) : large(rng);
        double const hi = (rng() & 1U) ? std::nextafter(lo, inf) : lo + unit(rng) * ((rng() & 1U) ? 1e-6 : 5.0);
        D const x(lo, hi);
        auto const s = x.sin();
        auto const c = x.cos();
        auto const t = x.tan();
        for (int i = 0; i <= 16; ++i) {
            double const p = i == 0 ? lo : i == 16 ? hi : lo + (hi - lo) * (i / 16.0);
            INFO("x = " << p << " in [" << lo << ", " << hi << "]");
            CHECK(s.contains(std::sin(p)));
            CHECK(c.contains(std::cos(p)));
            CHECK(t.contains(std::tan(p)));
        }
        // packed lanes agree with scalar
        WDI const w { WD(lo), WD(hi) };
        same_lane(w.sin(), 0, s);
        same_lane(w.cos(), 0, c);
        same_lane(w.tan(), 0, t);
    }
}

TEST_CASE("float sin and cos enclose every real point and packed lanes equal scalar", "[IA][trig]")
{
    std::mt19937_64 rng(7);
    std::uniform_real_distribution<float> small(-20.F, 20.F);
    std::uniform_real_distribution<float> large(-8e7F, 8e7F);
    for (int round = 0; round < 2000; ++round) {
        std::array<float, WF::size()> lo {}, hi {};
        for (std::size_t lane = 0; lane < WF::size(); ++lane) {
            float const base = (rng() & 1U) ? small(rng) : large(rng);
            lo[lane] = base;
            hi[lane] = (rng() & 1U) ? std::nextafter(base, finf) : base + std::abs(small(rng)) * 0.05F;
        }
        auto const x = lanes<WF>(lo, hi);
        auto const ws = x.sin();
        auto const wc = x.cos();
        auto const wt = x.tan();
        for (std::size_t lane = 0; lane < WF::size(); ++lane) {
            F const scalar(lo[lane], hi[lane]);
            INFO("[" << lo[lane] << ", " << hi[lane] << "]");
            same_lane(ws, lane, scalar.sin());
            same_lane(wc, lane, scalar.cos());
            same_lane(wt, lane, scalar.tan());
            for (int i = 0; i <= 8; ++i) {
                double const p = double(lo[lane]) + (double(hi[lane]) - double(lo[lane])) * (i / 8.0);
                CHECK(scalar.sin().inf() <= std::sin(p));
                CHECK(scalar.sin().sup() >= std::sin(p));
                CHECK(scalar.cos().inf() <= std::cos(p));
                CHECK(scalar.cos().sup() >= std::cos(p));
            }
        }
    }
}
