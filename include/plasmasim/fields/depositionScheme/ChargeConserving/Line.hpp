

#pragma once

#include "plasmasim/defines.hpp"

#include <acclib/types.hpp>

namespace plasmasim
{
    namespace currentDeposit
    {
        using namespace acclib;

        template<typename T_Item>
        struct Line
        {
            using type = T_Item;

            type m_startPt;
            type m_endPt;

            DEVICE_INLINE Line() = default;

            DEVICE_INLINE Line(type const& startPt, type const& endPt) : m_startPt(startPt), m_endPt(endPt)
            {
            }

            DEVICE_INLINE Line<type>& operator-=(type const& rhs)
            {
                m_startPt -= rhs;
                m_endPt -= rhs;
                return *this;
            }
        };

        template<typename T_Item>
        DEVICE_INLINE Line<T_Item> operator-(Line<T_Item> const& lhs, T_Item const& rhs)
        {
            return Line<T_Item>(lhs.m_startPt - rhs, lhs.m_endPt - rhs);
        }

        template<typename T_Item>
        DEVICE_INLINE Line<T_Item> operator-(T_Item const& lhs, Line<T_Item> const& rhs)
        {
            return Line<T_Item>(lhs - rhs.m_startPt, lhs - rhs.m_endPt);
        }


        template<int axisForX, int axisForY, int axisForZ>
        DEVICE_INLINE vec3_X permuteAxes(vec3_X const& vec)
        {
            return vec3_X(vec[axisForX], vec[axisForY], vec[axisForZ]);
        }

        template<int axisForX, int axisForY>
        DEVICE_INLINE vec2_X permuteAxes(vec2_X const& vec)
        {
            return vec2_X(vec[axisForX], vec[axisForY]);
        }


        template<int axisForX, int axisForY, int axisForZ, typename T_Item>
        DEVICE_INLINE Line<T_Item> permuteAxes(Line<T_Item> const& line)
        {
            Line<T_Item> result(
                permuteAxes<axisForX, axisForY, axisForZ>(line.m_startPt),
                permuteAxes<axisForX, axisForY, axisForZ>(line.m_endPt));
            return result;
        }

        template<int axisForX, int axisForY, typename T_Item>
        DEVICE_INLINE Line<T_Item> permuteAxes(Line<T_Item> const& line)
        {
            Line<T_Item> result(
                permuteAxes<axisForX, axisForY>(line.m_startPt),
                permuteAxes<axisForX, axisForY>(line.m_endPt));
            return result;
        }

    }

}
