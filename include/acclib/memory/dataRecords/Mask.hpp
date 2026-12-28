
#pragma once

#include "acclib/dimensions/NdVector.hpp"
#include "acclib/traits/ExchangeCount.hpp"
#include "acclib/types.hpp"

namespace acclib
{
    class Mask
    {
    public:
        Mask() = default;

        Mask(NeighborSide ex) : exchangeBits(1u << ex)
        {
        }

        Mask(uint32_t ex) : exchangeBits(1u << ex)
        {
        }

        virtual ~Mask() = default;

        operator uint32_t() const
        {
            return this->exchangeBits;
        }

        Mask& operator=(uint32_t other)
        {
            exchangeBits = other;
            return *this;
        }

        Mask operator+(Mask const& other) const
        {
            Mask result;
            result.exchangeBits = exchangeBits | other.exchangeBits;
            return result;
        }

        Mask operator&(Mask const& other) const
        {
            Mask result;
            result.exchangeBits = exchangeBits & other.exchangeBits;
            return result;
        }

        HOST_DEVICE_INLINE bool includesExchange(uint32_t ex) const
        {
            for(uint32_t i = 1; i < 27; i++)
            {
                if(isBitSet(i))
                {
                    uint32_t tmp = i;
                    uint32_t scratch_ex = ex;
                    while(scratch_ex >= 3)
                    {
                        scratch_ex /= 3;
                        tmp /= 3;
                    }
                    if(tmp % 3 == scratch_ex)
                        return true;
                }
            }
            return false;
        }

        HOST_DEVICE_INLINE bool isBitSet(uint32_t ex) const
        {
            return (exchangeBits & (1u << ex)) != 0;
        }

        Mask getOppositeMask() const
        {
            uint32_t tmp = 0;
            for(uint32_t i = 1; i < 27; i++)
            {
                if(isBitSet((NeighborSide) i))
                {
                    tmp |= (1u << getOppositeExchangeType((NeighborSide) i));
                }
            }
            Mask result;
            result.exchangeBits = tmp;
            return result;
        }

        static NeighborSide getOppositeExchangeType(uint32_t ex)
        {
            if(ex >= traits::ExchangeCount<AXES3>::value)
                throw std::runtime_error("parameter exceeds allowed maximum");

            Mask mask(ex);
            uint32_t tmp = 0;
            if(mask.includesExchange(POS_X))
                (tmp = tmp + (NEG_X));
            if(mask.includesExchange(NEG_X))
                tmp += POS_X;
            if(mask.includesExchange(Y_GROUP_START))
                (tmp = tmp + (TOP));
            if(mask.includesExchange(TOP))
                tmp += Y_GROUP_START;
            if(mask.includesExchange(X_GROUP_START))
                tmp += Z_GROUP_START;
            if(mask.includesExchange(Z_GROUP_START))
                tmp += X_GROUP_START;

            return (NeighborSide) tmp;
        }

        template<unsigned DIM>
        HOST_DEVICE_INLINE static NdVector<DIM> getNeighbourOffsets(uint32_t direction)
        {
            NdVector<DIM> tmp;

            for(uint32_t d = 0; d < DIM; ++d)
            {
                int const ternaryDigit(direction % 3);
                tmp[d] = (ternaryDigit == 2 ? -1 : ternaryDigit);
                direction /= 3;
            }
            return tmp;
        }

    protected:
        uint32_t exchangeBits{0u};
    };

    template<>
    HOST_DEVICE_INLINE NdVector<AXES1> Mask::getNeighbourOffsets(uint32_t direction)
    {
        return (direction == 2 ? NdVector<AXES1>(-1) : NdVector<AXES1>(direction));
    }

}
