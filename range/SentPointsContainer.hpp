#ifndef SENT_CONTAINER_HPP
#define SENT_CONTAINER_HPP

#ifdef MADVORO_WITH_MPI

#include <vector>
#include <algorithm>
#include <array>
#include "../exception/MadVoroException.hpp"
#include "FlatOctTreeFinder.hpp"
#include "RangeQueryData.h"

class SentPointsContainer
{
public:
    using ImageBitsets = std::array<MadVoro::DensePointBitset, NUM_IMAGE_CODES>;

    inline SentPointsContainer(const std::vector<int> &sentProc = std::vector<int>(),
                               const std::vector<std::vector<size_t>> &sentData = std::vector<std::vector<size_t>>(),
                               size_t pointCount = 0) :
        pointCount_(pointCount)
    {
        this->sentProc = sentProc;
        this->sentData = sentData;
        this->sentDataBitsetByImage_.reserve(sentProc.size());
        for(size_t i = 0; i < sentProc.size(); i++)
        {
            this->registerRankSlot(sentProc[i], i);
            this->sentDataBitsetByImage_.emplace_back();
            if(!sentData[i].empty())
            {
                MadVoro::DensePointBitset &bitset = this->sentDataBitsetByImage_.back()[ZERO_IMAGE_CODE];
                if(this->pointCount_ > 0)
                {
                    bitset.Reset(this->pointCount_);
                }
                for(const size_t dataIdx : sentData[i])
                {
                    if(this->pointCount_ > 0 && dataIdx >= this->pointCount_)
                    {
                        throw MadVoro::Exception::MadVoroException(
                            "SentPointsContainer: initial sent point index out of range");
                    }
                    if(this->pointCount_ == 0)
                    {
                        bitset.EnsureCapacity(dataIdx + 1);
                    }
                    bitset.Set(dataIdx);
                }
            }
        }
    }

    inline const MadVoro::DensePointBitset *getSentBitsetRank(int rank,
                                                              int imageCode = ZERO_IMAGE_CODE) const noexcept
    {
        if(imageCode < 0 || imageCode >= NUM_IMAGE_CODES)
        {
            return nullptr;
        }
        const size_t index = this->findRankIndexFast(rank);
        if(index == this->sentProc.size())
        {
            return nullptr;
        }
        const MadVoro::DensePointBitset &bitset = this->sentDataBitsetByImage_[index][imageCode];
        if(bitset.Size() == 0)
        {
            return nullptr;
        }
        return &bitset;
    }

    inline void addPointsAsSentBitset(int rank, const std::vector<size_t> &points,
                                      std::vector<size_t> &addedOut,
                                      int imageCode = ZERO_IMAGE_CODE)
    {
        addedOut.clear();
        if(points.empty())
        {
            return;
        }
        if(imageCode < 0 || imageCode >= NUM_IMAGE_CODES)
        {
            throw MadVoro::Exception::MadVoroException(
                "SentPointsContainer: imageCode out of range");
        }
        size_t rankIdx = this->findRankIndexFast(rank);
        if(rankIdx == this->sentProc.size())
        {
            this->initializeNewRank(rank);
        }
        MadVoro::DensePointBitset &bitset = this->sentDataBitsetByImage_[rankIdx][imageCode];
        if(bitset.Size() == 0 && this->pointCount_ > 0)
        {
            bitset.Reset(this->pointCount_);
        }
        std::vector<size_t> &sentList = this->sentData[rankIdx];
        for(const size_t dataIdx : points)
        {
            if(this->pointCount_ > 0 && dataIdx >= this->pointCount_)
            {
                throw MadVoro::Exception::MadVoroException(
                    "SentPointsContainer: sent point index out of range");
            }
            if(this->pointCount_ == 0)
            {
                bitset.EnsureCapacity(dataIdx + 1);
            }
            if(bitset.Insert(dataIdx))
            {
                addedOut.push_back(dataIdx);
                sentList.push_back(dataIdx);
            }
        }
    }

    inline bool addPointAsSentBitset(int rank, size_t dataIdx,
                                     int imageCode = ZERO_IMAGE_CODE)
    {
        if(this->pointCount_ > 0 && dataIdx >= this->pointCount_)
        {
            throw MadVoro::Exception::MadVoroException(
                "SentPointsContainer: sent point index out of range");
        }
        if(imageCode < 0 || imageCode >= NUM_IMAGE_CODES)
        {
            throw MadVoro::Exception::MadVoroException(
                "SentPointsContainer: imageCode out of range");
        }
        size_t rankIdx = this->findRankIndexFast(rank);
        if(rankIdx == this->sentProc.size())
        {
            this->initializeNewRank(rank);
        }
        MadVoro::DensePointBitset &bitset = this->sentDataBitsetByImage_[rankIdx][imageCode];
        if(this->pointCount_ > 0)
        {
            if(bitset.Size() == 0)
            {
                bitset.Reset(this->pointCount_);
            }
        }
        else
        {
            bitset.EnsureCapacity(dataIdx + 1);
        }
        if(!bitset.Insert(dataIdx))
        {
            return false;
        }
        this->sentData[rankIdx].push_back(dataIdx);
        return true;
    }

    inline const std::vector<int> &getSentProc() const{return this->sentProc;};

    inline std::vector<int> &getSentProc(){return this->sentProc;};

    inline const std::vector<std::vector<size_t>> &getSentData() const{return this->sentData;};

    inline std::vector<std::vector<size_t>> &getSentData(){return this->sentData;};

    inline const std::vector<size_t> &getSentData(size_t index) const{return this->sentData[index];};

    inline std::vector<size_t> &getSentData(size_t index){return this->sentData[index];};

    inline const std::vector<size_t> &getSentDataRank(int rank) const
    {
        size_t index = this->findRankIndexFast(rank);
        if(index == this->sentProc.size())
        {
            return this->emptyVector;
        }
        return this->sentData[index];
    };

    template<template<typename...> class Container, typename... Ts>
    inline Container<size_t> addPointsAsSent(int rank, const Container<size_t, Ts...> &points)
    {
        return this->addPointsAsSent(rank, points, ZERO_IMAGE_CODE);
    }

    template<template<typename...> class Container, typename... Ts>
    inline Container<size_t> addPointsAsSent(int rank, const Container<size_t, Ts...> &points, int imageCode)
    {
        Container<size_t> result;
        if(points.empty())
        {
            return result;
        }
        if(imageCode < 0 || imageCode >= NUM_IMAGE_CODES)
        {
            throw MadVoro::Exception::MadVoroException("SentPointsContainer: imageCode out of range");
        }
        size_t rankIdx = this->findRankIndexFast(rank);
        if(rankIdx == this->sentProc.size())
        {
            this->initializeNewRank(rank);
        }
        MadVoro::DensePointBitset &bitset = this->sentDataBitsetByImage_[rankIdx][imageCode];
        if(bitset.Size() == 0 && this->pointCount_ > 0)
        {
            bitset.Reset(this->pointCount_);
        }
        for(const size_t dataIdx : points)
        {
            if(this->pointCount_ > 0 && dataIdx >= this->pointCount_)
            {
                throw MadVoro::Exception::MadVoroException(
                    "SentPointsContainer: sent point index out of range");
            }
            if(this->pointCount_ == 0)
            {
                bitset.EnsureCapacity(dataIdx + 1);
            }
            if(bitset.Insert(dataIdx))
            {
                result.push_back(dataIdx);
                this->sentData[rankIdx].push_back(dataIdx);
            }
        }
        return result;
    }

    inline std::vector<size_t> addPointAsSent(int rank, const size_t &point)
    {
        return this->addPointsAsSent(rank, std::vector<size_t>({point}));
    }

    std::vector<int> sentProc;
    std::vector<std::vector<size_t>> sentData;
    const std::vector<size_t> emptyVector = std::vector<size_t>();

private:
    size_t pointCount_ = 0;
    std::vector<ImageBitsets> sentDataBitsetByImage_;
    std::vector<int> rankToSlot_;

    inline void registerRankSlot(int rank, size_t slot)
    {
        if(rank < 0)
        {
            throw MadVoro::Exception::MadVoroException("SentPointsContainer: negative MPI rank");
        }
        const size_t r = static_cast<size_t>(rank);
        if(r >= this->rankToSlot_.size())
        {
            this->rankToSlot_.resize(r + 1, -1);
        }
        this->rankToSlot_[r] = static_cast<int>(slot);
    }

    inline size_t findRankIndexFast(int rank) const noexcept
    {
        if(rank >= 0)
        {
            const size_t r = static_cast<size_t>(rank);
            if(r < this->rankToSlot_.size())
            {
                const int slot = this->rankToSlot_[r];
                return (slot >= 0) ? static_cast<size_t>(slot) : this->sentProc.size();
            }
        }
        return this->sentProc.size();
    }

    inline void initializeNewRank(int rank)
    {
        if(this->findRankIndexFast(rank) != this->sentProc.size())
        {
            throw MadVoro::Exception::MadVoroException("Rank is already in the SentPointsContainer");
        }
        const size_t newSlot = this->sentProc.size();
        this->sentProc.push_back(rank);
        this->sentData.emplace_back(std::vector<size_t>());
        this->sentDataBitsetByImage_.emplace_back();
        this->registerRankSlot(rank, newSlot);
    }
};

#endif // MADVORO_WITH_MPI

#endif // SENT_CONTAINER_HPP
