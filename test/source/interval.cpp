#include "pappus/interval/interval.hpp"
#include "pappus/interval/box.hpp"
#include "pappus/interval/iterator.hpp"
#include "pappus/interval/packing.hpp"
#include <iomanip>
#include <catch2/catch_all.hpp>
#include <functional>
#include <random>
#include <vector>

namespace fp = pappus::fp;

const auto inf = fp::inf;
const auto max = std::numeric_limits<double>::max();
const auto min = std::numeric_limits<double>::min();

using I = pappus::interval<double>;
const auto F = I::infinite();
const auto Z = I::zero();
const auto E = I::empty();

namespace {

bool interval_approx_equal(I const& lhs, I const& rhs, double scale = 32.0)
{
    if (lhs.is_empty() || rhs.is_empty()) return lhs == rhs;

    auto close = [scale](double a, double b) {
        if (a == b) return true;
        if (std::isnan(a) || std::isnan(b)) return std::isnan(a) && std::isnan(b);
        if (std::isinf(a) || std::isinf(b)) return a == b;

        auto tol = scale * std::numeric_limits<double>::epsilon() * std::max({1.0, std::fabs(a), std::fabs(b)});
        tol = std::max(tol, scale * std::numeric_limits<double>::denorm_min());
        return std::fabs(a - b) <= tol;
    };

    return close(lhs.inf(), rhs.inf()) && close(lhs.sup(), rhs.sup());
}

} // namespace

#define CHECK_IA_APPROX(actual, expected) CHECK(interval_approx_equal((actual), (expected)))

TEST_CASE("interval")
{
    CHECK(I(0, fp::pi).diameter() == fp::pi);
    CHECK(I::force_interval(3, 2) == I(2, 3));

    SECTION("subdivision_iterator")
    {
        I iv(0, 1);
        auto subdiv = iv.split(5);
        std::vector<I> parts;
        for (auto vv : subdiv)
            parts.push_back(vv);

        REQUIRE(parts.size() == 5);
        for (size_t i = 0; i < parts.size(); ++i)
            CHECK(parts[i] == iv.segment(i, parts.size()));

        I shifted(-2, 3);
        std::vector<I> shifted_parts;
        for (auto vv : shifted.split(5))
            shifted_parts.push_back(vv);

        REQUIRE(shifted_parts.size() == 5);
        for (size_t i = 0; i < shifted_parts.size(); ++i)
            CHECK(shifted_parts[i] == shifted.segment(i, shifted_parts.size()));
    }
}

TEST_CASE("packed subdomains preserve Cartesian leaves", "[IA]")
{
    pappus::box<float> domain { pappus::interval<float>(0, 2), pappus::interval<float>(10, 14) };
    std::array<std::size_t, 3> schedule { 0, 1, 1 };
    pappus::subdivision_plan plan(domain, schedule);
    pappus::packed_subdomains<float> pack(plan, 0);

    REQUIRE(plan.leaf_count() == 8);
    REQUIRE(pack.valid_lanes() == std::min(plan.leaf_count(), pappus::packed_subdomains<float>::width));
    alignas(eve::wide<float>) std::array<float, pappus::packed_subdomains<float>::width> xlo{};
    alignas(eve::wide<float>) std::array<float, pappus::packed_subdomains<float>::width> xhi{};
    alignas(eve::wide<float>) std::array<float, pappus::packed_subdomains<float>::width> ylo{};
    alignas(eve::wide<float>) std::array<float, pappus::packed_subdomains<float>::width> yhi{};
    eve::store(pack.lower(0), xlo.data());
    eve::store(pack.upper(0), xhi.data());
    eve::store(pack.lower(1), ylo.data());
    eve::store(pack.upper(1), yhi.data());
    for (std::size_t lane = 0; lane < pack.valid_lanes(); ++lane) {
        auto const leaf = plan.leaf(lane);
        CHECK(xlo[lane] <= leaf[0].inf());
        CHECK(xhi[lane] >= leaf[0].sup());
        CHECK(ylo[lane] <= leaf[1].inf());
        CHECK(yhi[lane] >= leaf[1].sup());
    }
}

TEST_CASE("packed interval lanes agree with scalar primitives", "[IA]")
{
    using S = float;
    using W = eve::wide<S>;
    using WI = pappus::interval<W>;
    using Pack = pappus::packed_subdomains<S, W>;

    pappus::box<S> domain { pappus::interval<S>(1, 5), pappus::interval<S>(2, 4) };
    std::array<std::size_t, 3> schedule { 0, 1, 0 };
    pappus::subdivision_plan plan(domain, schedule);
    Pack pack(plan, 0);
    WI const x(pack.lower(0), pack.upper(0));
    WI const y(pack.lower(1), pack.upper(1));
    auto const wide = x.pow(y) + x * y / y;

    alignas(W) std::array<S, Pack::width> lower{};
    alignas(W) std::array<S, Pack::width> upper{};
    eve::store(wide.inf(), lower.data());
    eve::store(wide.sup(), upper.data());
    for (std::size_t lane = 0; lane < pack.valid_lanes(); ++lane) {
        auto const leaf = plan.leaf(lane);
        auto const scalar = leaf[0].pow(leaf[1]) + leaf[0] * leaf[1] / leaf[1];
        CHECK(lower[lane] <= scalar.inf());
        CHECK(upper[lane] >= scalar.sup());
    }
}

TEST_CASE("packed interval lanes agree for trigonometric powers", "[IA]")
{
    using S = float;
    using W = eve::wide<S>;
    using WI = pappus::interval<W>;
    using Pack = pappus::packed_subdomains<S, W>;

    pappus::box<S> domain { pappus::interval<S>(-5, 5), pappus::interval<S>(-5, 5) };
    std::array<std::size_t, 4> schedule { 0, 1, 0, 1 };
    pappus::subdivision_plan plan(domain, schedule);
    Pack pack(plan, 0);
    WI const x(pack.lower(0), pack.upper(0));
    WI const y(pack.lower(1), pack.upper(1));
    auto const wide = x.sin() + x.cos() * x.pow(S { 2 }) + y;

    alignas(W) std::array<S, Pack::width> lower{};
    alignas(W) std::array<S, Pack::width> upper{};
    eve::store(wide.inf(), lower.data());
    eve::store(wide.sup(), upper.data());
    for (std::size_t lane = 0; lane < pack.valid_lanes(); ++lane) {
        auto const leaf = plan.leaf(lane);
        auto const scalar = leaf[0].sin() + leaf[0].cos() * leaf[0].pow(S { 2 }) + leaf[1];
        CHECK(lower[lane] <= scalar.inf());
        CHECK(upper[lane] >= scalar.sup());
        CHECK(upper[lane] == Catch::Approx(scalar.sup()).margin(1e-4F));
    }
}

TEST_CASE("packed subdomains report a partial final pack", "[IA]")
{
    using S = float;
    using W = eve::wide<S>;
    using Pack = pappus::packed_subdomains<S, W>;
    pappus::box<S> domain { pappus::interval<S>(-1, 1), pappus::interval<S>(0, 2) };
    std::array<std::size_t, 3> schedule { 0, 1, 0 };
    pappus::subdivision_plan plan(domain, schedule);
    Pack pack(plan, 1);

    REQUIRE(pack.first_leaf() == 1);
    REQUIRE(pack.valid_lanes() == std::min(Pack::width, plan.leaf_count() - 1));
    for (std::size_t lane = 0; lane < pack.valid_lanes(); ++lane) {
        auto const leaf = plan.leaf(pack.first_leaf() + lane);
        alignas(W) std::array<S, Pack::width> lower{};
        eve::store(pack.lower(0), lower.data());
        CHECK(lower[lane] <= leaf[0].inf());
    }
}

TEST_CASE("packed subdomains refill preserves leaf mapping", "[IA]")
{
    using S = float;
    using W = eve::wide<S>;
    using Pack = pappus::packed_subdomains<S, W>;
    pappus::box<S> domain { pappus::interval<S>(-1, 1), pappus::interval<S>(2, 6) };
    std::array<std::size_t, 4> schedule { 0, 1, 0, 1 };
    pappus::subdivision_plan plan(std::move(domain), schedule);
    Pack pack(plan, 0);
    auto const first = Pack::width < plan.leaf_count() ? Pack::width : 0;
    pack.refill(plan, first);
    alignas(W) std::array<S, Pack::width> lower{};
    alignas(W) std::array<S, Pack::width> upper{};
    eve::store(pack.lower(0), lower.data());
    eve::store(pack.upper(1), upper.data());
    for (std::size_t lane = 0; lane < pack.valid_lanes(); ++lane) {
        auto const leaf = plan.leaf(first + lane);
        CHECK(lower[lane] == leaf[0].inf());
        CHECK(upper[lane] == leaf[1].sup());
    }
}

TEST_CASE("addition", "[IA]")
{
    // operator+
    CHECK(F + F == F);
    CHECK(E + E == E);
    CHECK(+I(3, 4) == I(3, 4));
    CHECK(I(3, 4) + I(-6, 2) == I(-3, 6));
    CHECK(I(3, 4) + 5 == I(8, 9));
    CHECK(5 + I(3, 4) == I(8, 9));
}

TEST_CASE("subtraction", "[IA]")
{
    CHECK(-I(4, 5) == I(-5, -4));
    CHECK(-I(-max, inf) == I(-inf, max));
    CHECK(E.is_empty());
    CHECK((-E).is_empty());
    CHECK(F - F == F);
    CHECK(I(4, 5) - I(3, 7) == I(-3, 2));
    CHECK(I(-inf, -max) - I(-inf, -max) == F);
    CHECK(I(3, 4) - 5 == I(-2, -1));
}

TEST_CASE("multiplication", "[IA]")
{
    CHECK(E * E == E);
    CHECK(F * F == F);
    CHECK(E * I(4, 5) == E);
    CHECK(I(4, 5) * E == E);
    CHECK(E * Z == E);
    CHECK(Z * E == E);
    CHECK(3 * E == E);
    CHECK(E * 3 == E);
    CHECK(E * 0.0 == E);
    CHECK(0.0 * E == E);
    CHECK(F * 0 == Z);
    CHECK(I(2, 4) * 5 == I(10, 20));
    CHECK(5 * I(2, 4) == I(10, 20));
    CHECK(I(-inf, max) * 0 == Z);
    CHECK(I(max, inf) * Z == Z);
    CHECK(Z * I(max, inf) == Z);
    CHECK(Z * I(-inf, max) == Z);

    CHECK(I(4, 5) * I(2, 3) == I(8, 15)); // P*P
    CHECK(I(4, 5) * I(-2, 3) == I(-10, 15)); // P*M
    CHECK(I(4, 5) * I(-3, -2) == I(-15, -8)); // P*N
    CHECK(I(-3, -2) * I(4, 5) == I(-15, -8)); // N*P
    CHECK(I(-3, 2) * I(-4, 5) == I(-15, 12)); // M*M
    CHECK(I(-3, 2) * I(-5, -4) == I(-10, 15)); // M*N
    CHECK(I(-3, -2) * I(4, 5) == I(-15, -8)); // N*P
    CHECK(I(-3, -2) * I(-4, 5) == I(-15, 12)); // N*M
    CHECK(I(-3, -2) * I(-5, -4) == I(8, 15)); // N*N
}

TEST_CASE("division", "[IA]")
{
    CHECK(E / E == E);
    CHECK(E / F == E);
    CHECK(F / E == E);
    CHECK(I(3, 4) / 2 == I(1.5, 2));
    CHECK(I(3, 4) / -2 == I(-2, -1.5));
    CHECK(I(-4, -3) / 2 == I(-2, -1.5));
    CHECK(I(-4, -3) / -2 == I(1.5, 2));
    CHECK(I(3, 4) / 0 == E);
    CHECK(F / 0 == E);

    CHECK_IA_APPROX(I(-3, -2) / I(-5, -4), I("0.4", "0.75")); // N1/N1
    CHECK(I(-3, -2) / Z == E); // N1/Z
    CHECK(I(-3, -2) / I(-4, 0) == I(0.5, inf)); // N1/N0
    CHECK(I(-3, -2) / I(-4, 5) == F); // N1/M
    CHECK(I(-3, -2) / I(0, 4) == I(-inf, -0.5)); // N1/P0
    CHECK(I(-3, -2) / I(4, 5) == I("-0.75", "-0.4")); // N1/P1
    CHECK(Z / Z == E); // Z/Z
    CHECK(Z / I(-3, -2) == Z); // Z/N
    CHECK(Z / I(-3, 2) == Z); // Z/M
    CHECK(Z / I(2, 3) == Z); // Z/P
    CHECK(I(-2, 0) / I(-5, -4) == I(0, 0.5)); // N0/N1
    CHECK(I(-2, 0) / Z == E); // N0/Z
    CHECK(I(-2, 0) / I(-4, 0) == I(0, inf)); // N0/N0
    CHECK(I(-3, 0) / I(-4, 2) == F); // N0/M
    CHECK(I(-2, 0) / I(0, 4) == I(-inf, 0)); // N0/P0
    CHECK(I(-2, 0) / I(4, 5) == I(-0.5, 0)); // N0/P1
    CHECK(I(-3, 2) / I(-5, -4) == I(-0.5, 0.75)); // M/N1
    CHECK(I(-3, 2) / Z == E); // M/Z
    CHECK(I(-3, 2) / I(-4, 0) == F); // M/N0
    CHECK(I(-3, 2) / I(-4, 5) == F); // M/M
    CHECK(I(-3, 2) / I(0, 5) == F); // M/P0
    CHECK(I(-3, 2) / I(4, 5) == I(-0.75, 0.5)); // M/P1
    CHECK(I(0, 2) / I(-5, -4) == I(-0.5, 0.0)); // P0/N1
    CHECK(I(0, 2) / Z == E); // P0/Z
    CHECK(I(0, 2) / I(-4, 0) == I(-inf, 0)); // P0/N0
    CHECK(I(0, 2) / I(-4, 5) == F); // P0/M
    CHECK(I(0, 2) / I(0, 5) == I(0, inf)); // P0/P0
    CHECK(I(0, 2) / I(4, 5) == I(0, 0.5)); // P0/P1
    CHECK(I(2, 3) / I(-5, -4) == I("-0.75", "-0.4")); // P1/N1
    CHECK(I(2, 3) / Z == E); // P1/Z
    CHECK(I(2, 3) / I(-4, 0) == I(-inf, -0.5)); // P1/N0
    CHECK(I(2, 3) / I(-4, 5) == F); // P1/M
    CHECK(I(2, 3) / I(0, 4) == I(0.5, inf)); // P1/P0
    CHECK_IA_APPROX(I(2, 3) / I(4, 5), I("0.4", "0.75")); // P1/P1
    CHECK_IA_APPROX(1 / I(10, 10), I("0.1"));
    CHECK(1 / I(10, 10) == I(10, 10).inv());

    CHECK(I(-30, -15) / I(-5, -3) == I(3, 10));
    CHECK_IA_APPROX(I(0.9, 2.0) / I(0.1, 1.1), I(0.8181818181818181, 20));
    CHECK(I(0.1, 1.1) / I(0.25, 4.0) == I(0.025, 4.4));
    CHECK(I(0.25, 4) / 4 == I(0.0625, 1));
    CHECK(I(0.25, 4) / Z == E);
    CHECK(I(0, 1) / I(0, 1) == I(0, fp::inf));
    CHECK(I(-1, 1) / I(0, 1) == F);
    CHECK(I(-1, 1) / I(-1, 1) == F);
}

TEST_CASE("inverse", "[IA]")
{
    CHECK(E.inv() == E);
    CHECK(Z.inv() == E);
    CHECK(F.inv() == F);
    CHECK_IA_APPROX(I(10, 10).inv(), I("0.1"));
    CHECK(I(0.5, 1.5).inv() == 1 / I(0.5, 1.5));
    CHECK(I(-4, -2).inv() == I(-0.5, -0.25));
    CHECK(I(-2, 0).inv() == I(-inf, -0.5));
    CHECK(I(-4, 2).inv() == F);
    CHECK(I(-2, 4).inv() == F);
    CHECK(I(0, 2).inv() == I(0.5, inf));
    CHECK(I(2, 4).inv() == I(0.25, 0.5));
}

TEST_CASE("optimize_bounds", "[IA]")
{
    pappus::box<double> x { I(0.0, 1.0), I(0.0, 2.0) };
    auto f = [](auto const& bx) { return bx[0] + bx[1]; };

    auto result = pappus::optimize_bounds(f, x, 1e-6, 64);
    CHECK(result.contains(I(0.0, 3.0)));
}

TEST_CASE("scalar base pow", "[IA]")
{
    CHECK(pow(2.0, I(2.0, 3.0)) == I(4.0, 8.0));
    CHECK(pow(4.0, I(-1.0, 1.0)) == I(0.25, 4.0));
    CHECK(pow(-2.0, I(0.5, 1.5)) == E);
}

TEST_CASE("trigonometric functions", "[IA]")
{
    SECTION("sin")
    {
        CHECK(F.sin() == I(-1, 1));
        CHECK(E.sin() == E);
        CHECK(Z.sin() == Z);
        CHECK(I(0, fp::pi).sin() == I(0, 1));
        CHECK_IA_APPROX(I(fp::pi, fp::pi).sin(), I(1.224646799147353e-16, 1.2246467991473535e-16));
        CHECK_IA_APPROX(I(0.5, 0.5).sin(), I(0.47942553860420295, 0.47942553860420306));
        CHECK_IA_APPROX(I(0.5, 1.67).sin(), I(0.47942553860420295, 1.0));
        CHECK(I(0.5, 8.5).sin() == I(-1, 1));
        CHECK_IA_APPROX(I(1.67, 3.2).sin(), I(-0.058374143427580093, 0.99508334981018032));
        CHECK_IA_APPROX(I(1.67,3.2).sin(), I(-0.058374143427580093, 0.99508334981018032));
        CHECK_IA_APPROX(I(2.1, 5.6).sin(), I(-1.0, 0.86320936664887382));
        CHECK_IA_APPROX(I(-4.5, 0.1).sin(), I(-1.0, 0.97753011766509712));
        CHECK(I(1.3, 6.3).sin() == I(-1.0, 1.0));
        CHECK_IA_APPROX(I(-1.0, -0.5).sin(), I(-0.84147098480789662, -0.47942553860420295));
        CHECK(I(-10, 10).sin() == I(-1, 1));
        CHECK_IA_APPROX(I(3, 3.5).sin(), I(-0.35078322768961989, 0.14112000805986724));
        CHECK_IA_APPROX(I(-3.5, -3).sin(), I(-0.14112000805986724, 0.35078322768961989));
        CHECK(I(-3.5, 3).sin() == I(-1, 1));
        CHECK_IA_APPROX(I(10, 12).sin(), I(-1, -0.53657291800043483));
        CHECK_IA_APPROX(I(13, 14).sin(), I(0.42016703682664086, 0.99060735569487046));
        CHECK_IA_APPROX(I(10, 14).sin(), I(-1, 0.99060735569487046));
        CHECK_IA_APPROX(I(14, 16).sin(), I(-0.28790331666506536, 1));
        CHECK_IA_APPROX(I(-11, -10).sin(), I(0.54402111088936966, 1));
        CHECK_IA_APPROX(I(-14, -13).sin(), I(-0.99060735569487046, -0.42016703682664086));
        CHECK_IA_APPROX(I(-16, -14).sin(), I(-1, 0.28790331666506536));
        CHECK_IA_APPROX(I(-102, -100).sin(), I(-0.99482679135840646, 0.5063656411097589));
        CHECK(I(4.6e15, 4.7e15).sin() == I(-1, 1));
        CHECK_IA_APPROX(I(4503599627370495, 4503599627370496).sin(), I(0.87421730262363495, 1.0));
        auto tiny_negative = -std::numeric_limits<double>::denorm_min();
        CHECK_IA_APPROX(I(tiny_negative, fp::half_pi).sin(), I(tiny_negative, 1.0));
    }

    SECTION("cos")
    {
        CHECK(F.cos() == I(-1, 1));
        CHECK(E.cos() == E);
        CHECK_IA_APPROX(Z.cos(), I(1, 1));
        CHECK_IA_APPROX(I(0.5).cos(), I(0.87758256189037265, 0.87758256189037287));
        CHECK_IA_APPROX(I(fp::pi, fp::pi).cos(), I(-1, -1));
        CHECK_IA_APPROX(I(0.5, 1.67).cos(), I(-0.099041036598728024, 0.87758256189037287));
        CHECK_IA_APPROX(I(2.1, 5.6).cos(), I(-1.0, 0.77556587851024972));
        CHECK(I(0.5, 8.5).cos() == I(-1.0, 1.0));
        CHECK_IA_APPROX(I(1.67, 3.2).cos(), I(-1.0, -0.099041036598727997));
        CHECK_IA_APPROX(I(-1.0, -0.5).cos(), I(0.54030230586813965, 0.87758256189037287));
        CHECK(I(-10, 10).cos() == I(-1, 1));
        CHECK_IA_APPROX(I(3, 3.5).cos(), I(-1, -0.93645668729079623));
        CHECK_IA_APPROX(I(-3.5, -3).cos(), I(-1, -0.93645668729079623));
        CHECK(I(-3.5, 3).cos() == I(-1, 1));
        CHECK_IA_APPROX(I(10, 12).cos(), I(-0.83907152907645255, 0.84385395873249225));
        CHECK_IA_APPROX(I(13, 14).cos(), I(0.13673721820783358, 0.9074467814501963));
        CHECK_IA_APPROX(I(10, 14).cos(), I(-0.83907152907645255, 1));
        CHECK_IA_APPROX(I(14, 16).cos(), I(-1, 0.13673721820783363));
        CHECK_IA_APPROX(I(-11, -10).cos(), I(-0.83907152907645255, 0.0044256979880507863));
        CHECK_IA_APPROX(I(-14, -13).cos(), I(0.13673721820783358, 0.9074467814501963));
        CHECK_IA_APPROX(I(-16, -14).cos(), I(-1, 0.13673721820783363));
        CHECK_IA_APPROX(I(-102, -100).cos(), I(0.10158570369662133, 1));
        CHECK(I(4.6e15, 4.7e15).cos() == I(-1, 1));
        CHECK_IA_APPROX(I(4503599627370495, 4503599627370496).cos(), I(-0.48553486774222065, 0.47329288595430913));
        auto tiny_negative = -std::numeric_limits<double>::denorm_min();
        CHECK_IA_APPROX(I(tiny_negative, fp::half_pi).cos(), I(0.0, 1.0));
    }

    SECTION("large float arguments")
    {
        // Issue #10: float fmod reduction selected the wrong quadrant for
        // |a| ~ 1e6..5e7, returning enclosures that missed the true value.
        // Reference values computed at 60 digits.
        using IF = pappus::interval<float>;
        CHECK(IF(42961608.F, 42961612.F).sin().contains(-0.560451569952407F));
        CHECK(IF(42961608.F, 42961612.F).sin().inf() >= -1.F);
        CHECK(IF(42961608.F, 42961612.F).sin().sup() <= 1.F);
        CHECK(IF(6772500.5F, 6772501.F).cos().contains(0.998523575507824F));
        // Small arguments must stay tight, not fall back to [-1, 1].
        CHECK(IF(0.5F, 0.5F).sin().inf() > 0.47F);
        CHECK(IF(0.5F, 0.5F).sin().sup() < 0.49F);
    }

    SECTION("tan")
    {
        CHECK_IA_APPROX(I(0.5).tan(), I(0.54630248984379037, 0.5463024898437906));
        CHECK(I(0.5, 1.67).tan() == F);
        CHECK_IA_APPROX(I(1.67, 3.2).tan(), I(-10.047182299210307, 0.058473854459578652));
        CHECK(I(6.638314112824137, 8.38263151220128).tan() == F);
        CHECK_IA_APPROX(I(0.0, 1.0).tan(), I(0.0, 1.5574077246549025));
        CHECK_IA_APPROX(I(-1.0, 0.0).tan(), I(-1.5574077246549025, 0.0));
        CHECK(I(-2.0, -1.0).tan() == F);
        CHECK(I(202, 203).tan() == F);
    }

    SECTION("asin")
    {
        CHECK(E.asin() == E);
        CHECK(I(-6, -3).asin() == E);
        CHECK(I(0.9, 2).asin() == I(0.9, 1).asin());
        CHECK(I(3, 4).asin() == E);
        CHECK(I(3, 5).asin() == E);
        CHECK_IA_APPROX(I(-1.5, -0.5).asin(), I(-1.5707963267948968, -0.52359877559829882));
        CHECK_IA_APPROX(I(-0.5, 0.5).asin(), I(-0.52359877559829904, 0.52359877559829904));
        // I("0.1") spans [nextafter(0.1,-inf), nextafter(0.1,+inf)] due to directed rounding of "0.1"
        CHECK_IA_APPROX(I("0.1").asin(), I(0x1.9a49276037882p-4, 0x1.9a49276037885p-4));
    }

    SECTION("acos")
    {
        CHECK(E.acos() == E);
        CHECK_IA_APPROX(I(-1.5, -0.5).acos(), I(2.0943951023931953, 3.1415926535897936));
        CHECK_IA_APPROX(I(-0.5,0.5).acos(), I(1.0471975511965976, 2.0943951023931962));
        CHECK_IA_APPROX(I("0.1").acos(), I(1.4706289056333366, 1.470628905633337));
    }

    SECTION("atan")
    {
        CHECK(E.atan() == E);
        // atan(0) = 0 exactly; the zero guard in cr_floor/cr_ceil preserves it
        CHECK(Z.atan() == Z);
        // atan(±∞) = ±π/2; the conservative enclosure stays finite.
        CHECK(!F.atan().is_infinite());
        CHECK_IA_APPROX(I(1.0).atan(), I(0x1.921fb54442d17p-1, 0x1.921fb54442d19p-1));
        CHECK_IA_APPROX(I(-1.0).atan(), I(-0x1.921fb54442d19p-1, -0x1.921fb54442d17p-1));
        CHECK_IA_APPROX(I(0.5).atan(), I(0x1.dac670561bb4ep-2, 0x1.dac670561bb5p-2));
        CHECK_IA_APPROX(I(-0.5).atan(), I(-0x1.dac670561bb5p-2, -0x1.dac670561bb4ep-2));
        CHECK_IA_APPROX(I(2.0).atan(), I(0x1.1b6e192ebbe43p+0, 0x1.1b6e192ebbe45p+0));
        CHECK_IA_APPROX(I(-2.0).atan(), I(-0x1.1b6e192ebbe45p+0, -0x1.1b6e192ebbe43p+0));
        CHECK_IA_APPROX(I(0.5, 1.0).atan(), I(0x1.dac670561bb4ep-2, 0x1.921fb54442d19p-1));
        CHECK_IA_APPROX(I(-1.0, 1.0).atan(), I(-0x1.921fb54442d19p-1, 0x1.921fb54442d19p-1));
        CHECK_IA_APPROX(I(-10.0, 10.0).atan(), I(-0x1.789bd2c160055p+0, 0x1.789bd2c160055p+0));
        // atan is monotone — result must be contained in (-π/2, π/2)
        CHECK(I(0.0, 1.0).atan().inf() == 0.0);
        CHECK(I(-1.0, 0.0).atan().sup() == 0.0);
    }
}

TEST_CASE("hyperbolic functions", "[IA]")
{
    SECTION("sinh")
    {
        CHECK(E.sinh() == E);
        CHECK_IA_APPROX(I(0.5).sinh(), I(0.5210953054937473, 0.5210953054937474));
        CHECK_IA_APPROX(I(0.5, 1.67).sinh(), I(0.5210953054937473, 2.5619603657712102));
        CHECK_IA_APPROX(I(-4.5, 0.1).sinh(), I(-45.00301115199179, 0.10016675001984404));
        // negative-only intervals: verifies both lo and hi are sound
        CHECK_IA_APPROX(I(-1.0, -0.5).sinh(), I(-1.1752011936438016004, -0.52109530549374727393));
        CHECK_IA_APPROX(I(-2.0, -0.5).sinh(), I(-3.6268604078470194629, -0.52109530549374727393));
    }

    SECTION("cosh")
    {
        CHECK(E.cosh() == E);
        CHECK_IA_APPROX(I(0.5).cosh(), I(1.1276259652063807, 1.127625965206381));
        CHECK_IA_APPROX(I(0.5, 1.67).cosh(), I(1.1276259652063807, 2.750207431409957));
        CHECK_IA_APPROX(I(-4.5, 0.1).cosh(), I(1.0, 45.01412014853004));
    }

    SECTION("tanh")
    {
        // glibc's tanh ignores fesetround entirely; we use nextafter of nearest.
        CHECK(E.tanh() == E);
        CHECK(Z.tanh() == Z);  // tanh(0) = 0 exactly, zero guard preserves it
        CHECK_IA_APPROX(I(0.5, 1.67).tanh(), I(0x1.d9353d7568af2p-2, 0x1.dcf457a7e97c4p-1));
        CHECK_IA_APPROX(I(-4.5, 0.1).tanh(), I(-0x1.ffdfa72153984p-1, 0x1.983d7795f413bp-4));
        // negative-only intervals: previously broken by fmin/fmax workaround
        CHECK_IA_APPROX(I(-1.0, -0.5).tanh(), I(-0x1.85efab514f395p-1, -0x1.d9353d7568af2p-2));
        CHECK_IA_APPROX(I(-2.0, -0.5).tanh(), I(-0x1.ed9505e1bc3d5p-1, -0x1.d9353d7568af2p-2));
    }
}

TEST_CASE("trancendental functions", "[IA]")
{
    SECTION("exp")
    {
        CHECK(E.exp() == E);
        CHECK_IA_APPROX(Z.exp(), I(1));

        CHECK_IA_APPROX(I(1/2.).exp(), I(1.648721270700128, 1.6487212707001282));
        CHECK_IA_APPROX(I(0.1).exp(), I(1.1051709180756475e+00, 1.1051709180756477e+00));
        CHECK_IA_APPROX(I(1).exp(), I(2.718281828459045, 2.7182818284590455));
        CHECK_IA_APPROX(I(999).exp(), I(max, fp::inf));
        CHECK_IA_APPROX(I(-999).exp(), I(0, 4.94066e-324)); 
        CHECK_IA_APPROX(I(-10, -5).exp(), I(4.539992976248485e-5, 0.006737946999085468));
        CHECK_IA_APPROX(I(-5, 9).exp(), I(0.006737946999085467, 8103.083927575384));
        CHECK_IA_APPROX(I(9.0,11.0).exp(), I(8103.083927575383, 59874.141715197824));
        CHECK_IA_APPROX(I(-3.5).exp(), I(0.030197383422318497, 0.0301973834223185));
        CHECK_IA_APPROX(I(3.5).exp(), I(33.11545195869231, 33.11545195869232));
    }

    SECTION("log")
    {
        CHECK(E.log() == E);
        CHECK_IA_APPROX(I(1/2.).log(), I(-6.931471805599454e-01, -6.9314718055994529e-01));
        CHECK_IA_APPROX(I(0.1).log(), I(-2.3025850929940459e+00, -2.3025850929940455e+00));
        CHECK(I(-4, 0).log() == E); 
    }
}

TEST_CASE("pow with an infinite exponent endpoint", "[IA]")
{
    constexpr auto pinf = std::numeric_limits<double>::infinity();
    CHECK(I(0.5, 1.0).pow(pinf) == I(0.0, 1.0));
    CHECK(I(0.5, 1.0).pow(-pinf) == I(1.0, pinf));
    CHECK(I(0.2, 0.5).pow(pinf) == Z);
    CHECK(I(2.0, 3.0).pow(-pinf) == Z);
    CHECK(I(2.0, 3.0).pow(pinf) == I(pinf, pinf));
    CHECK(I(0.5, 2.0).pow(pinf) == I(0.0, pinf));
    CHECK(I(0.5, 1.0).pow(I(0.0, pinf)) == I(0.0, 1.0));
    CHECK(I(0.5, 1.0).pow(I(-pinf, 0.0)) == I(1.0, pinf));
    CHECK(I(2.0, 3.0).pow(I(0.0, pinf)) == I(1.0, pinf));
    CHECK(I(-1.0, 1.0).pow(I(0.0, pinf)).inf() == 0.0);

    // Zero base: 0^(+inf) = 0 and 0^(-inf) = +inf (limit convention). The union over a doubly
    // infinite exponent is therefore [0, inf], a sound (if wide) enclosure.
    CHECK(Z.pow(pinf) == Z);
    CHECK(Z.pow(-pinf) == I(pinf, pinf));
    CHECK(Z.pow(I(-pinf, pinf)) == I(0.0, pinf));
    // Intermediate finite exponents stay enclosed for a doubly infinite exponent interval.
    auto const full = I(0.5, 2.0).pow(I(-pinf, pinf));
    CHECK(full.inf() == 0.0);
    CHECK(full.sup() == pinf);
    // An empty base stays empty.
    CHECK(E.pow(pinf).is_empty());
}

TEST_CASE("pow with an infinite exponent endpoint in packed lanes", "[IA]")
{
    using W = eve::wide<double, eve::fixed<4>>;
    using IW = pappus::interval<W>;
    constexpr auto pinf = std::numeric_limits<double>::infinity();
    // lanes: [0.5,1], [0.2,0.5], [2,3], [0.5,2]; each packed lane must enclose the scalar result
    // (the packed path has no integer fast path, so x^0 is [1-eps, 1+eps] rather than exactly 1)
    IW const x { W { 0.5, 0.2, 2.0, 0.5 }, W { 1.0, 0.5, 3.0, 2.0 } };
    auto const up = x.pow(IW { W(0.0), W(pinf) });
    auto const down = x.pow(IW { W(-pinf), W(0.0) });
    auto const all = x.pow(IW { W(-pinf), W(pinf) });
    for (int lane = 0; lane < 4; ++lane) {
        auto const xl = I(x.inf().get(lane), x.sup().get(lane));
        auto const ul = xl.pow(I(0.0, pinf));
        auto const dl = xl.pow(I(-pinf, 0.0));
        auto const al = xl.pow(I(-pinf, pinf));
        INFO("lane " << lane);
        CHECK(up.inf().get(lane) <= ul.inf());
        CHECK(up.sup().get(lane) >= ul.sup());
        CHECK(down.inf().get(lane) <= dl.inf());
        CHECK(down.sup().get(lane) >= dl.sup());
        CHECK(all.inf().get(lane) <= al.inf());
        CHECK(all.sup().get(lane) >= al.sup());
    }
    // bases touching zero, crossing zero, or unbounded: the finite endpoint 0 must contribute x^0 = 1
    IW const y { W { 0.0, -2.0, 2.0, 0.5 }, W { 0.5, 0.5, pinf, 4.0 } };
    for (auto const& e : { I(0.0, pinf), I(-pinf, 0.0), I(-0.0, pinf) }) {
        auto const r = y.pow(IW { W(e.inf()), W(e.sup()) });
        for (int lane = 0; lane < 4; ++lane) {
            auto const sl = I(y.inf().get(lane), y.sup().get(lane)).pow(e);
            INFO("lane " << lane << " exponent [" << e.inf() << "," << e.sup() << "]");
            CHECK(!r.is_empty().get(lane));
            CHECK(r.inf().get(lane) <= sl.inf());
            CHECK(r.sup().get(lane) >= sl.sup());
        }
    }
    // [0.5,1]^[0,inf] must contain 0.5 = 0.5^1 and reach 0
    CHECK(up.inf().get(0) == 0.0);
    CHECK(up.sup().get(0) >= 1.0);
}

TEST_CASE("negative integer power of a tiny base stays non-empty", "[IA]")
{
    using IF = pappus::interval<float>;
    constexpr auto finf = std::numeric_limits<float>::infinity();
    IF const x { 3.19243e-4F, 3.89346e-2F };
    for (int p : { -50, -60, -80, -100 }) {
        auto const r = x.pow(p);
        INFO("p = " << p);
        CHECK(!r.is_empty());
        CHECK(r.inf() >= 0.0F);
        CHECK(r.sup() == finf);
    }
    // negative base, odd negative exponent: every point has a defined negative value
    IF const n { -3.89346e-2F, -3.19243e-4F };
    for (int p : { -51, -61, -81, -101 }) {
        auto const r = n.pow(p);
        INFO("p = " << p);
        CHECK(!r.is_empty());
        CHECK(r.inf() == -finf);
        CHECK(r.sup() <= 0.0F);
    }
    // exponent interval containing 0 must contain 1, and the tiny-power end must reach 0 and inf
    auto const wide = x.pow(IF { -100.0F, 100.0F });
    CHECK(!wide.is_empty());
    CHECK(wide.inf() >= 0.0F);
    CHECK(wide.inf() <= 1.0F);
    CHECK(wide.sup() >= 1.0F);
    CHECK(wide.sup() == finf);
}

TEMPLATE_TEST_CASE("negative integer power of a denormal base stays non-empty", "[IA]", float, double)
{
    using IT = pappus::interval<TestType>;
    constexpr auto tinf = std::numeric_limits<TestType>::infinity();
    constexpr auto dmin = std::numeric_limits<TestType>::denorm_min();
    // |x|^p underflows to exactly zero (not just below): the clamp must yield +0, not -0
    for (int p : { -3, -4 }) {
        auto const pos = IT { dmin }.pow(p);
        auto const neg = IT { -dmin }.pow(p);
        INFO("p = " << p);
        CHECK(!pos.is_empty());
        CHECK(pos.sup() == tinf);
        CHECK(!neg.is_empty());
        CHECK(((p & 1) ? neg.inf() == -tinf : neg.sup() == tinf));
    }
    auto const mid = IT { TestType(0.001) }.pow(std::same_as<TestType, float> ? -31 : -111);
    CHECK(!mid.is_empty());
    CHECK(mid.sup() == tinf);
}

TEST_CASE("negative integer power of a tiny base stays non-empty in packed lanes", "[IA]")
{
    using W = eve::wide<float, eve::fixed<4>>;
    using IW = pappus::interval<W>;
    IW const x { W(3.19243e-4F), W(3.89346e-2F) };
    IW const n { W(-3.89346e-2F), W(-3.19243e-4F) };
    for (int p : { -50, -80 }) {
        auto const r = x.pow(p);
        INFO("p = " << p);
        CHECK(eve::none(r.is_empty()));
        CHECK(eve::all(r.inf() >= W(0.0F)));
    }
    for (int p : { -51, -81 }) {
        auto const r = n.pow(p);
        INFO("p = " << p);
        CHECK(eve::none(r.is_empty()));
        CHECK(eve::all(r.sup() <= W(0.0F)));
    }
}

TEST_CASE("power functions", "[IA]")
{
    SECTION("integer power")
    {
        CHECK(I(0, 3).pow(2) == I(0, 9));
        CHECK(I(2, 3).pow(2) == I(4, 9));
        CHECK(I(-3, 0).pow(2) == I(0, 9));
        CHECK(I(-3, -2).pow(2) == I(4, 9));
        CHECK(I(-3, 2).pow(2) == I(0, 9));

        CHECK(I(0, 3).pow(2) == I(0, 3).square());
        CHECK(I(2, 3).pow(2) == I(2, 3).square());
        CHECK(I(-3, 0).pow(2) == I(-3, 0).square());
        CHECK(I(-3, -2).pow(2) == I(-3, -2).square());
        CHECK(I(-3, 2).pow(2) == I(-3, 2).square());

        CHECK(I(0, 3).pow(3) == I(0, 27));
        CHECK(I(2, 3).pow(3) == I(8, 27));
        CHECK(I(-3, 0).pow(3) == I(-27, 0));
        CHECK(I(-3, -2).pow(3) == I(-27, -8));
        CHECK(I(-3, 2).pow(3) == I(-27, 8));

        CHECK_IA_APPROX(I(0, 3).pow(-2), I(1/9., fp::inf));
        CHECK_IA_APPROX(I(-3, 0).pow(-2), I(1/9., fp::inf));
        CHECK_IA_APPROX(I(-3, 2).pow(-2), I(1/9., fp::inf));
        CHECK_IA_APPROX(I(2, 3).pow(-2), I(1/9., 1./4));
        CHECK(I(1, 2).pow(-3) == I(1/8., 1.));
        CHECK_IA_APPROX(I(0, 3).pow(-3), I(1/27., fp::inf));
        CHECK(I(-1, 2).pow(-3) == F);

        CHECK(E.pow(0) == E);
    }

    SECTION("double power")
    {
        CHECK(Z.pow(1.1) == Z);
        CHECK(Z.pow(0.0) == E);
        CHECK(Z.pow(1/10.) == Z);
        CHECK(Z.pow(-1/10.) == E);
        CHECK(E.pow(0.0) == E);
        CHECK(I(2.5).pow(3) == I(15.625));
        CHECK(I(-3,4).pow(0.5) == I(0, 2));
        CHECK(I(-3,4).pow(0.5) == I(-3,4).pow(1/2.));
    }
}

TEST_CASE("interval::tan() regression: pole at the domain's own lower edge")
{
    // The old quadrant-comparison guard (get_quadrant(a) vs get_quadrant(b))
    // treated [pi/2, pi] as pole-free -- tan is actually unbounded
    // immediately to the right of pi/2, and pi/2 itself is undefined.
    // fp::trig::has_tan_pole replaces it; this is the concrete case that
    // exposed the old bug.
    auto const half_pi = fp::half_pi_v<double>;
    auto const pi = fp::pi_v<double>;
    CHECK(I(half_pi, pi).tan() == F);
    // Same failure mode one period later.
    CHECK(I(half_pi + fp::two_pi_v<double>, pi + fp::two_pi_v<double>).tan() == F);
    // A domain comfortably inside one branch (no pole touched at all)
    // must still return a normal finite bound.
    CHECK(I(0.0, 1.0).tan() != F);
}

TEST_CASE("interval::pow(double) does not invoke UB for a huge integral exponent")
{
    // std::fmod(p, 1) == 0 for p far outside int's range used to be cast
    // directly via static_cast<int>(p) -- implementation-defined/UB. This
    // just needs to not crash/misbehave and to fall through to the general
    // real-power path instead.
    auto const huge = std::ldexp(1.0, 40); // integral, far outside int range
    auto const result = I(2.0, 3.0).pow(huge);
    CHECK(std::isfinite(result.inf()));
    CHECK((result.sup() == fp::inf || std::isfinite(result.sup())));
}


TEST_CASE("wide interval construction and accessors", "[IA][wide]")
{
    using W = eve::wide<double>;
    using IW = pappus::interval<W>;
    constexpr auto n = W::size();

    std::vector<double> los(n), his(n);
    for (std::size_t i = 0; i < n; ++i) { los[i] = static_cast<double>(i); his[i] = static_cast<double>(i) + 1.0; }
    IW iv(W(los.data()), W(his.data()));

    for (std::size_t i = 0; i < n; ++i) {
        CHECK(iv.inf().get(i) == los[i]);
        CHECK(iv.sup().get(i) == his[i]);
    }
}

TEST_CASE("wide interval arithmetic matches scalar reference", "[IA][wide]")
{
    using W = eve::wide<double>;
    using IW = pappus::interval<W>;
    constexpr auto n = W::size();

    // One representative case per lane (cycles through sign classes if
    // n > case count, truncates if n < case count).
    std::vector<I> a_cases { I(4, 5), I(4, 5), I(4, 5), I(-3, -2), I(-3, 2), I(-3, 2) };
    std::vector<I> b_cases { I(2, 3), I(-2, 3), I(-3, -2), I(4, 5), I(-4, 5), I(-5, -4) };

    std::vector<double> alo(n), ahi(n), blo(n), bhi(n);
    std::vector<I> expected(n);
    for (std::size_t i = 0; i < n; ++i) {
        auto const& a = a_cases[i % a_cases.size()];
        auto const& b = b_cases[i % b_cases.size()];
        alo[i] = a.inf(); ahi[i] = a.sup();
        blo[i] = b.inf(); bhi[i] = b.sup();
        expected[i] = a + b; // placeholder, overwritten per operator below
    }
    IW wa(W(alo.data()), W(ahi.data()));
    IW wb(W(blo.data()), W(bhi.data()));

    auto check_lanewise = [&](IW const& result, auto op) {
        for (std::size_t i = 0; i < n; ++i) {
            auto const& a = a_cases[i % a_cases.size()];
            auto const& b = b_cases[i % b_cases.size()];
            auto const ref = op(a, b);
            CHECK(result.inf().get(i) == ref.inf());
            CHECK(result.sup().get(i) == ref.sup());
        }
    };

    check_lanewise(wa + wb, [](I const& a, I const& b) { return a + b; });
    check_lanewise(wa - wb, [](I const& a, I const& b) { return a - b; });
    check_lanewise(wa * wb, [](I const& a, I const& b) { return a * b; });
    check_lanewise(wa / wb, [](I const& a, I const& b) { return a / b; });
}

TEST_CASE("batch_evaluate_ia matches scalar segment evaluation", "[IA][wide]")
{
    auto f = [](auto x) { return x * x - x; };
    I const x0(-1, 1);

    for (int depth : { 2, 4, 6 }) {
        auto const n_leaves = 1 << depth;
        auto reference = I::empty();
        for (int i = 0; i < n_leaves; ++i) {
            reference |= f(x0.segment(static_cast<std::size_t>(i), static_cast<std::size_t>(n_leaves)));
        }
        auto const batched = pappus::batch_evaluate_ia(f, x0, n_leaves);
        CHECK(batched == reference);
    }
}
