
#pragma once

#include "Selection.hpp"
#include "acclib/Environment_iface.hpp"
#include "acclib/dimensions/NdVector.hpp"
#include "acclib/dimensions/ExtentLayout.hpp"

namespace acclib
{
    template<unsigned DIM>
    class GridPartition
    {
    public:
        using Size = NdVector<DIM>;

        constexpr GridPartition& operator=(GridPartition const&) = default;

        void init(Size const& partitionExtent, Size const& fullGridExtent, Size const& partitionOrigin)
        {
            grid_domain = Selection<DIM>(fullGridExtent);
            whole_domain = Selection<DIM>(fullGridExtent);
            ownedDomain = Selection<DIM>(partitionExtent, partitionOrigin);
        }

        void setLocalRegionOffset(Size const& offset)
        {
            ownedDomain = Selection<DIM>(ownedDomain.size, offset);
        }

        void setGlobalRegionOffset(Size const& offset)
        {
            whole_domain = Selection<DIM>(whole_domain.size, offset);
        }

        Selection<DIM> getFullRegion() const
        {
            return grid_domain;
        }

        Selection<DIM> getGlobalRegion() const
        {
            return whole_domain;
        }

        Selection<DIM> getLocalRegion() const
        {
            return ownedDomain;
        }

    private:
        friend class Environment<DIM>;

        Selection<DIM> grid_domain;

        Selection<DIM> whole_domain;

        Selection<DIM> ownedDomain;

        GridPartition() = default;

        static GridPartition<DIM>& sharedInstance()
        {
            static GridPartition<DIM> instance;
            return instance;
        }

        virtual ~GridPartition() = default;

        GridPartition(GridPartition const& gc)
        {
        }
    };


}
