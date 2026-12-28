

#pragma once

#include "acclib/algorithms/math.hpp"
#include "acclib/math/complex/Complex.hpp"

#include <limits>
#include <type_traits>

namespace acclib::math::besselFuncs
{
    namespace detail
    {
        template<typename T, unsigned T_funcOrder, typename T_CoeffSetA, typename T_CoeffSetB>
        struct ComplexCylinderFunc
        {
            using Complex = alpaka::Complex<T>;
            static_assert(T_funcOrder <= 1u);
            static constexpr bool isFloatPrecision = std::is_same_v<T, float>;

            HOST_DEVICE_INLINE static Complex series(Complex const& z)
            {
                Complex term(1);
                Complex sum(1);
                Complex const multiplier = T(-0.25) * (z * z);
                constexpr T eps = std::numeric_limits<T>::epsilon();
                for(unsigned k = 1u; k <= 24u; ++k)
                {
                    term *= multiplier / T(k * (k + T_funcOrder));
                    sum += term;
                    if(maxAbsComponent(term) <= eps * maxAbsComponent(sum))
                        break;
                }
                if constexpr(T_funcOrder == 1u)
                    return sum * (z * T(0.5));
                else
                    return sum;
            }

            HOST_DEVICE_INLINE static Complex backwardRecurrence(Complex const& z)
            {
                constexpr unsigned count = isFloatPrecision ? 32u : 80u;
                Complex current(isFloatPrecision ? T(0x1p-40) : T(1));
                Complex next(0);
                Complex sum(0);
                Complex correction(0);
                Complex const u(z.imag(), -z.real());
                Complex const twoOverU = T(2) / u;
                for(unsigned k = count; k > 0u; --k)
                {
                    Complex const increment = T(2) * current - correction;
                    Complex const updated = sum + increment;
                    correction = (updated - sum) - increment;
                    sum = updated;
                    Complex const previous = (T(k) * twoOverU) * current + next;
                    next = current;
                    current = previous;
                }
                Complex const denominator = sum + (current - correction);
                Complex const phase(math::cos(z.real()), -math::sin(z.real()));
                if constexpr(T_funcOrder == 0u)
                    return normalize(current, denominator) * phase;
                else
                {
                    Complex const value = normalize(next, denominator) * phase;
                    return Complex(-value.imag(), value.real());
                }
            }

            HOST_DEVICE_INLINE static Complex evaluateLargeArgument(Complex const& z)
            {
                T_CoeffSetA a;
                T_CoeffSetB b;
                constexpr unsigned count = isFloatPrecision ? 4u : 12u;
                T const scale = maxAbsComponent(z);
                Complex const w = z / scale;
                T const normSquared = w.real() * w.real() + w.imag() * w.imag();
                T const jetRadius = math::sqrt(normSquared);
                Complex const inverse = (Complex(w.real(), -w.imag()) / normSquared) / scale;
                Complex const reciprocalSquared = inverse * inverse;
                Complex p(0);
                Complex q(0);
                for(unsigned k = count; k > 0u; --k)
                {
                    p = a[k - 1u] + reciprocalSquared * p;
                    q = b[k - 1u] + reciprocalSquared * q;
                }
                p = T(1) + reciprocalSquared * p;
                q = inverse * (T_funcOrder == 0u ? T(-0.125) + reciprocalSquared * q : T(0.375) + reciprocalSquared * q);

                T const halfSumRoot = math::sqrt(T(0.5) * (jetRadius + w.real()));
                constexpr T twoInvPiBessel = Pi<T>::twoInvPi;
                Complex const leadingFactor = Complex(halfSumRoot, -w.imag() / (T(2) * halfSumRoot))
                                          * ((math::sqrt(twoInvPiBessel) / math::sqrt(scale)) / jetRadius);

                T const y = z.imag();
                T const decay = math::exp(-y);
                T const expScaledCosh = T(0.5) * (T(1) + decay * decay);
                T const expScaledSinh = y < T(1) ? decay * math::sinh(y) : T(0.5) * (T(1) - decay * decay);
                T const c = math::cos(z.real());
                T const s = math::sin(z.real());
                Complex const cosine(c * expScaledCosh, -s * expScaledSinh);
                Complex const sine(s * expScaledCosh, c * expScaledSinh);
                T const oneOverRootTwo = T(0.707106781186547524400844362104849039);
                if constexpr(T_funcOrder == 0u)
                    return leadingFactor
                           * (p * ((cosine + sine) * oneOverRootTwo) - q * ((sine - cosine) * oneOverRootTwo));
                else
                    return leadingFactor
                           * (p * ((sine - cosine) * oneOverRootTwo) + q * ((sine + cosine) * oneOverRootTwo));
            }

            HOST_DEVICE_INLINE static Complex evaluate(Complex const& input, bool const scaled)
            {
                constexpr T typeMaxValue = std::numeric_limits<T>::max();
                if(!(math::abs(input.real()) <= typeMaxValue) || !(math::abs(input.imag()) <= typeMaxValue))
                {
                    T const nan = std::numeric_limits<T>::quiet_NaN();
                    return Complex(nan, nan);
                }
                bool const reflect = input.real() < T(0);
                Complex const right = reflect ? -input : input;
                bool const conjugate = right.imag() < T(0);
                Complex const z(right.real(), math::abs(right.imag()));
                T const largest = maxAbsComponent(z);
                constexpr T expansionCutoff = isFloatPrecision ? T(12) : T(32);
                T const normSquared = largest <= expansionCutoff ? z.real() * z.real() + z.imag() * z.imag()
                                                                       : expansionCutoff * expansionCutoff;
                Complex value;
                if(normSquared <= T(16))
                {
                    value = series(z);
                    if(scaled)
                        value *= math::exp(-z.imag());
                }
                else
                {
                    value = normSquared < expansionCutoff * expansionCutoff ? backwardRecurrence(z) : evaluateLargeArgument(z);
                    if(z.imag() == T(0))
                        value.imag(T(0));
                    if(z.real() == T(0))
                    {
                        if constexpr(T_funcOrder == 0u)
                            value.imag(T(0));
                        else
                            value.real(T(0));
                    }
                    if(!scaled && z.imag() != T(0))
                    {
                        T const factor = math::exp(z.imag() * T(0.25));
                        value = Complex(unscaleValue(value.real(), factor), unscaleValue(value.imag(), factor));
                    }
                }
                if(conjugate)
                    value.imag(-value.imag());
                if constexpr(T_funcOrder == 1u)
                    if(reflect)
                        value = -value;
                return value;
            }

        private:
            HOST_DEVICE_INLINE static T maxAbsComponent(Complex const& z)
            {
                return math::max(math::abs(z.real()), math::abs(z.imag()));
            }

            HOST_DEVICE_INLINE static Complex normalize(Complex const& value, Complex const& sum)
            {
                T const scale = maxAbsComponent(sum);
                auto const a = value / scale;
                auto const b = sum / scale;
                return (a * Complex(b.real(), -b.imag())) / (b.real() * b.real() + b.imag() * b.imag());
            }

            HOST_DEVICE_INLINE static T unscaleValue(T const value, T const factor)
            {
                if(value == T(0))
                    return value;
                return ((value * factor) * factor) * factor * factor;
            }
        };
    }

    template<typename T, unsigned T_funcOrder>
    struct ComplexCylinderFunc
        : detail::ComplexCylinderFunc<
              T,
              T_funcOrder,
              std::conditional_t<
                  std::is_same_v<T, float>,
                  std::conditional_t<T_funcOrder == 0u, coeffSetAFloat_t, coeffSetA1Float_t>,
                  std::conditional_t<T_funcOrder == 0u, coeffSetADouble_t, coeffSetA1Double_t>>,
              std::conditional_t<
                  std::is_same_v<T, float>,
                  std::conditional_t<T_funcOrder == 0u, coeffSetBFloat_t, coeffSetB1Float_t>,
                  std::conditional_t<T_funcOrder == 0u, coeffSetBDouble_t, coeffSetB1Double_t>>>
    {
        static_assert(std::is_same_v<T, float> || std::is_same_v<T, double>);
        using result = alpaka::Complex<T>;

        HOST_DEVICE_INLINE result operator()(result const& z) const
        {
            return this->evaluate(z, false);
        }
    };

    template<typename T>
    struct J0<alpaka::Complex<T>> : ComplexCylinderFunc<T, 0u>
    {
    };

    template<typename T>
    struct J1<alpaka::Complex<T>> : ComplexCylinderFunc<T, 1u>
    {
    };

    template<typename T>
    struct J0e<alpaka::Complex<T>> : ComplexCylinderFunc<T, 0u>
    {
        using result = alpaka::Complex<T>;

        HOST_DEVICE_INLINE result operator()(result const& z) const
        {
            return this->evaluate(z, true);
        }
    };

    template<typename T>
    struct J1e<alpaka::Complex<T>> : ComplexCylinderFunc<T, 1u>
    {
        using result = alpaka::Complex<T>;

        HOST_DEVICE_INLINE result operator()(result const& z) const
        {
            return this->evaluate(z, true);
        }
    };
}
