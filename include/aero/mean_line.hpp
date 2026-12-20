#pragma once

// Mean lines of wing sections, per chord.
namespace aero {
// The NACA four-digit mean line: two parabolas that meet at the highest point.
struct MeanLine {
    double camber{};         // maximum height / chord
    double position{0.4};    // its position / chord
    bool operator==(const MeanLine&) const = default;
    double height(double x) const {
        if (camber == 0) return 0;
        const double m = camber, p = position;
        return x < p ? m/(p*p)*(2*p*x-x*x) : m/((1-p)*(1-p))*(1-2*p+2*p*x-x*x);
    }
    double slope(double x) const {
        const double p = position;
        return camber == 0 ? 0 : 2*camber*(p-x)/(x < p ? p*p : (1-p)*(1-p));
    }
};
// Between two wing sections the height of the mean line varies linearly along the span.
struct MixedLine {
    MeanLine inner, outer;
    double fraction{};       // 0 at the inner section, 1 at the outer one
    MixedLine() = default;
    MixedLine(const MeanLine& line) : inner(line), outer(line) {}
    MixedLine(const MeanLine& in, const MeanLine& out, double f) : inner(in), outer(out), fraction(f) {}
    bool flat() const { return inner.camber == 0 && outer.camber == 0; }
    double height(double x) const { return mix(inner.height(x), [&] { return outer.height(x); }); }
    double slope(double x) const { return mix(inner.slope(x), [&] { return outer.slope(x); }); }
private:
    // With one line on both sides its value is returned as it is, without rounding.
    template <class Other> double mix(double in, Other out) const {
        return inner == outer ? in : in+fraction*(out()-in);
    }
};
}  // namespace aero
