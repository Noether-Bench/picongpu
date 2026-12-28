
#pragma once

#include "acclib/assert.hpp"
#include "acclib/memory/buffers/Exchange.hpp"
#include "acclib/particles/views/ExchangePopView.hpp"
#include "acclib/particles/views/ExchangePushView.hpp"

namespace acclib
{
    template<class PAGE, class PAGEINDEX, unsigned DIM>
    class ExchangeStackView
    {
    public:
        ExchangeStackView(Exchange<PAGE, AXES1>& stack, Exchange<PAGEINDEX, AXES1>& indexStack)
            : stack(stack)
            , indexStack(indexStack)
        {
        }

        ExchangeTakeBox<exchangeIndex_t, PAGE, DIM> getHostExchangePopView()
        {
            return ExchangeTakeBox<exchangeIndex_t, PAGE, DIM>(
                stack.getHostStore().getAccessor(),
                indexStack.getHostStore().getAccessor());
        }

        ExchangePutBox<exchangeIndex_t, PAGE, DIM> getDeviceExchangePushView()
        {
            ACCLIB_ASSERT(stack.getDeviceStore().hasActiveCountOnDevice() == true);
            ACCLIB_ASSERT(indexStack.getDeviceStore().hasActiveCountOnDevice() == true);
            return ExchangePutBox<exchangeIndex_t, PAGE, DIM>(
                stack.getDeviceStore().data(),
                (exchangeIndex_t*) alpaka::getPtrNative(stack.getDeviceStore().deviceActiveCount()),
                stack.getDeviceStore().maxExtentND().componentProduct(),
                AppendDataView<exchangeIndex_t, PAGEINDEX>(
                    indexStack.getDeviceStore().data(),
                    (exchangeIndex_t*) alpaka::getPtrNative(indexStack.getDeviceStore().deviceActiveCount())));
        }

        ExchangeTakeBox<exchangeIndex_t, PAGE, DIM> getDeviceExchangePopView()
        {
            return ExchangeTakeBox<exchangeIndex_t, PAGE, DIM>(
                stack.getDeviceStore().getAccessor(),
                indexStack.getDeviceStore().getAccessor());
        }

        void applySize(size_t const size)
        {
            JobTicket split = eventHub::currentTransactionEvent();
            JobTicket e1;

            if(!Environment<>::get().isDeviceDirectComm())
            {
                eventHub::openTransaction(split);
                indexStack.getHostStore().applySize(size);
                stack.getHostStore().applySize(size);
                e1 = eventHub::closeTransaction();
            }

            eventHub::openTransaction(split);
            indexStack.getDeviceStore().applySize(size);
            JobTicket e2 = eventHub::closeTransaction();
            eventHub::openTransaction(split);
            stack.getDeviceStore().applySize(size);
            JobTicket e3 = eventHub::closeTransaction();

            eventHub::assignTransactionEvent(e1 + e2 + e3);
        }

        size_t getHostItemCount()
        {
            size_t result = 0u;
            if(Environment<>::get().isDeviceDirectComm())
                result = indexStack.getDeviceStore().size();
            else
                result = indexStack.getHostStore().size();

            return result;
        }

        size_t getDeviceEntryCount()
        {
            return indexStack.getDeviceStore().size();
        }

        size_t getDeviceParticleCount()
        {
            return stack.getDeviceStore().size();
        }

        size_t getHostParticleCount()
        {
            if(Environment<>::get().isDeviceDirectComm())
                return stack.getDeviceStore().size();

            return stack.getHostStore().size();
        }

        size_t getParticleCapacity()
        {
            size_t result = 0u;
            if(Environment<>::get().isDeviceDirectComm())
                result = stack.getDeviceStore().maxExtentND().componentProduct();
            else
                result = stack.getHostStore().maxExtentND().componentProduct();

            return result;
        }

    private:
        Exchange<PAGE, AXES1>& getStackRef()
        {
            return stack;
        }

        Exchange<PAGE, AXES1>& stack;
        Exchange<PAGEINDEX, AXES1>& indexStack;
    };
}
