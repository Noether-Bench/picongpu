
#pragma once

#include <acclib/math/math.hpp>
#include <acclib/types.hpp>

#include <iostream>

namespace plasmasim
{
    namespace plugins
    {
        namespace farFieldEmission
        {
            template<typename V, typename T>
            struct norm_vector : public V
            {

                HOST_DEVICE_INLINE norm_vector(T x, T y, T z)
                {
                    this->x() = x;
                    this->y() = y;
                    this->z() = z;
                }


                HOST_DEVICE_INLINE norm_vector() = default;


                HOST_DEVICE_INLINE norm_vector(V const& other)
                {
                    this->x() = other.x();
                    this->y() = other.y();
                    this->z() = other.z();
                }

                HOST_DEVICE_INLINE norm_vector(norm_vector const& other) = default;

                HOST_DEVICE_INLINE static norm_vector<V, T> zero()
                {
                    return norm_vector(0, 0, 0);
                }


                template<typename O, typename Q>
                HOST_DEVICE_INLINE norm_vector(norm_vector<O, Q> const& other)
                {
                    this->x() = (T) other.x();
                    this->y() = (T) other.y();
                    this->z() = (T) other.z();
                }

                HOST_DEVICE_INLINE norm_vector& operator=(norm_vector const& other) = default;

                HOST_DEVICE_INLINE T& operator[](uint32_t dim)
                {
                    return (&(this->x()))[dim];
                }

                HOST_DEVICE_INLINE const T& operator[](uint32_t dim) const
                {
                    return (&(this->x()))[dim];
                }


                HOST_DEVICE_INLINE norm_vector<V, T> operator+(norm_vector<V, T> const& other) const
                {
                    return norm_vector<V, T>(this->x() + other.x(), this->y() + other.y(), this->z() + other.z());
                }


                HOST_DEVICE_INLINE norm_vector<V, T> operator-(norm_vector<V, T> const& other) const
                {
                    return norm_vector<V, T>(this->x() - other.x(), this->y() - other.y(), this->z() - other.z());
                }


                HOST_DEVICE_INLINE T operator*(norm_vector<V, T> const& other) const
                {
                    return this->x() * other.x() + this->y() * other.y() + this->z() * other.z();
                }


                HOST_DEVICE_INLINE norm_vector<V, T> operator*(T const scalar) const
                {
                    return norm_vector(scalar * this->x(), scalar * this->y(), scalar * this->z());
                }


                HOST_DEVICE_INLINE norm_vector<V, T> operator/(T const scalar) const
                {
                    return norm_vector(this->x() / scalar, this->y() / scalar, this->z() / scalar);
                }


                HOST_DEVICE_INLINE norm_vector<V, T> operator%(norm_vector<V, T> const& other) const
                {
                    return norm_vector(
                        this->y() * other.z() - this->z() * other.y(),
                        this->z() * other.x() - this->x() * other.z(),
                        this->x() * other.y() - this->y() * other.x());
                }


                HOST_DEVICE_INLINE T magnitude(void) const
                {
                    return acclib::math::sqrt(this->x() * this->x() + this->y() * this->y() + this->z() * this->z());
                }


                HOST_DEVICE_INLINE norm_vector<V, T> normalizedDirection(void) const
                {
                    return *this / magnitude();
                }


                HOST_DEVICE_INLINE void operator+=(norm_vector<V, T> const& other)
                {
                    this->x() += other.x();
                    this->y() += other.y();
                    this->z() += other.z();
                }


                HOST_DEVICE_INLINE void operator*=(T const scalar)
                {
                    this->x() *= scalar;
                    this->y() *= scalar;
                    this->z() *= scalar;
                }
            };

        }
    }
}


template<typename V, typename T>
HOST_INLINE std::ostream& operator<<(std::ostream& os, plasmasim::plugins::farFieldEmission::norm_vector<V, T> const& v)
{
    os << " ( " << v.x() << " , " << v.y() << " , " << v.z() << " ) ";
    return os;
}
