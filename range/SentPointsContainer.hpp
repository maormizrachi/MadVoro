#ifndef SENT_CONTAINER_HPP
#define SENT_CONTAINER_HPP

#ifdef MADVORO_WITH_MPI

#include <vector>
#include <unordered_set>
#include <algorithm>
#include "../exception/MadVoroException.hpp"
#include "FlatOctTreeFinder.hpp"

class SentPointsContainer
{
public:
    // Using unordered_set for O(1) lookup instead of O(log N) for flat_set
    using PointsSet = std::unordered_set<size_t>;

    inline SentPointsContainer(const std::vector<int> &sentProc = std::vector<int>(), const std::vector<std::vector<size_t>> &sentData = std::vector<std::vector<size_t>>())
    {
        this->sentProc = sentProc;
        this->sentData = sentData;
        for(size_t i = 0; i < sentProc.size(); i++)
        {
            this->sentDataSet.emplace_back(PointsSet(sentData[i].begin(), sentData[i].end()));
        }
    }

    inline SentPointsContainer(const std::vector<int> &sentProc,
                               const std::vector<std::vector<size_t>> &sentData,
                               size_t pointCount,
                               bool keepHashSets) :
        bitsetMode_(true), keepHashSets_(keepHashSets), pointCount_(pointCount)
    {
        this->sentProc = sentProc;
        this->sentData = sentData;
        this->sentDataBitset_.reserve(sentProc.size());
        if(this->keepHashSets_)
        {
            this->sentDataSet.reserve(sentProc.size());
        }
        for(size_t i = 0; i < sentProc.size(); i++)
        {
            this->registerRankSlot(sentProc[i], i);
            this->sentDataBitset_.emplace_back(pointCount);
            MadVoro::DensePointBitset &bitset = this->sentDataBitset_.back();
            for(const size_t dataIdx : sentData[i])
            {
                if(dataIdx >= this->pointCount_)
                {
                    throw MadVoro::Exception::MadVoroException(
                        "SentPointsContainer: initial sent point index out of range");
                }
                bitset.Set(dataIdx);
            }
            if(this->keepHashSets_)
            {
                this->sentDataSet.emplace_back(PointsSet(sentData[i].begin(), sentData[i].end()));
            }
        }
    }

    inline bool isBitsetMode() const noexcept { return this->bitsetMode_; }

    inline const MadVoro::DensePointBitset *getSentBitsetRank(int rank) const noexcept
    {
        const size_t index = this->findRankIndexFast(rank);
        if(index == this->sentProc.size())
        {
            return nullptr;
        }
        return &this->sentDataBitset_[index];
    }

    inline void addPointsAsSentBitset(int rank, const std::vector<size_t> &points,
                                      std::vector<size_t> &addedOut)
    {
        addedOut.clear();
        if(points.empty())
        {
            return;
        }
        size_t rankIdx = this->findRankIndexFast(rank);
        if(rankIdx == this->sentProc.size())
        {
            this->initializeNewRank(rank);
        }
        MadVoro::DensePointBitset &bitset = this->sentDataBitset_[rankIdx];
        std::vector<size_t> &sentList = this->sentData[rankIdx];
        for(const size_t dataIdx : points)
        {
            if(dataIdx >= this->pointCount_)
            {
                throw MadVoro::Exception::MadVoroException(
                    "SentPointsContainer: sent point index out of range");
            }
            if(bitset.Insert(dataIdx))
            {
                addedOut.push_back(dataIdx);
                sentList.push_back(dataIdx);
                if(this->keepHashSets_)
                {
                    this->sentDataSet[rankIdx].insert(dataIdx);
                }
            }
        }
    }

    inline bool addPointAsSentBitset(int rank, size_t dataIdx)
    {
        if(dataIdx >= this->pointCount_)
        {
            throw MadVoro::Exception::MadVoroException(
                "SentPointsContainer: sent point index out of range");
        }
        size_t rankIdx = this->findRankIndexFast(rank);
        if(rankIdx == this->sentProc.size())
        {
            this->initializeNewRank(rank);
        }
        if(!this->sentDataBitset_[rankIdx].Insert(dataIdx))
        {
            return false;
        }
        this->sentData[rankIdx].push_back(dataIdx);
        if(this->keepHashSets_)
        {
            this->sentDataSet[rankIdx].insert(dataIdx);
        }
        return true;
    }

    inline void addPointsAsSentVerified(int rank, const std::vector<size_t> &refPoints,
                                        std::vector<size_t> &addedOut, bool &bitsetMismatch)
    {
        addedOut.clear();
        bitsetMismatch = false;
        if(refPoints.empty())
        {
            return;
        }
        size_t rankIdx = this->findRankIndexFast(rank);
        if(rankIdx == this->sentProc.size())
        {
            this->initializeNewRank(rank);
        }
        PointsSet &hashSet = this->sentDataSet[rankIdx];
        MadVoro::DensePointBitset &bitset = this->sentDataBitset_[rankIdx];
        std::vector<size_t> &sentList = this->sentData[rankIdx];
        for(const size_t dataIdx : refPoints)
        {
            if(dataIdx >= this->pointCount_)
            {
                throw MadVoro::Exception::MadVoroException(
                    "SentPointsContainer: verified sent point index out of range");
            }
            const bool notInHash = (hashSet.find(dataIdx) == hashSet.end());
            const bool notInBitset = !bitset.Test(dataIdx);
            if(notInHash != notInBitset)
            {
                bitsetMismatch = true;
            }
            if(notInHash)
            {
                addedOut.push_back(dataIdx);
                hashSet.insert(dataIdx);
                bitset.Set(dataIdx);
                sentList.push_back(dataIdx);
            }
        }
    }

    inline const std::vector<int> &getSentProc() const{return this->sentProc;};

    inline std::vector<int> &getSentProc(){return this->sentProc;};

    inline const std::vector<std::vector<size_t>> &getSentData() const{return this->sentData;};

    inline std::vector<std::vector<size_t>> &getSentData(){return this->sentData;};

    inline const std::vector<size_t> &getSentData(size_t index) const{return this->sentData[index];};

    inline std::vector<size_t> &getSentData(size_t index){return this->sentData[index];};

    inline const std::vector<PointsSet> &getSentDataSet() const{return this->sentDataSet;};

    inline std::vector<PointsSet> &getSentDataSet(){return this->sentDataSet;};

    inline const std::vector<size_t> &getSentDataRank(int rank) const
    {
        size_t index = this->findRankIndex(rank);
        if(index == this->sentProc.size())
        {
            return this->emptyVector;
        }
        return this->sentData[index];
    };

    inline const PointsSet &getSentDataSet(size_t index) const{return this->sentDataSet[index];};

    inline PointsSet &getSentDataSet(size_t index){return this->sentDataSet[index];};

    inline const PointsSet &getSentDataSetRank(int rank) const
    {
        size_t index = this->findRankIndex(rank);
        if(index == this->sentProc.size())
        {
            return this->emptySet;
        }
        return this->sentDataSet[index];
    };

    template<template<typename...> class Container, typename... Ts>
    inline Container<size_t> addPointsAsSent(int rank, const Container<size_t, Ts...> &points)
    {
        Container<size_t> result;
        if(points.empty())
        {
            return result; // `result` is empty
        }
        
        size_t rankIdx = this->findRankIndex(rank);
        if(rankIdx == this->sentProc.size())
        {
            // `_rank` is new
            this->initializeNewRank(rank);
        }

        for(const size_t &dataIdx : points)
        {
            if(this->sentDataSet[rankIdx].find(dataIdx) == this->sentDataSet[rankIdx].end())
            {
                // `_data` was not sent before
                result.push_back(dataIdx);
                this->sentDataSet[rankIdx].insert(dataIdx);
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
    std::vector<PointsSet> sentDataSet;
    const std::vector<size_t> emptyVector = std::vector<size_t>();
    const PointsSet emptySet = PointsSet();

private:
    bool bitsetMode_ = false;
    bool keepHashSets_ = true;
    size_t pointCount_ = 0;
    std::vector<MadVoro::DensePointBitset> sentDataBitset_;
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

    inline size_t findRankIndex(int rank) const
    {
        if(this->bitsetMode_)
        {
            return this->findRankIndexFast(rank);
        }
        return std::distance(this->sentProc.cbegin(), std::find(this->sentProc.cbegin(), this->sentProc.cend(), rank));
    }

    inline void initializeNewRank(int rank)
    {
        if(this->findRankIndex(rank) != this->sentProc.size())
        {
            throw MadVoro::Exception::MadVoroException("Rank is already in the SentPointsContainer");
        }
        const size_t newSlot = this->sentProc.size();
        this->sentProc.push_back(rank);
        this->sentData.emplace_back(std::vector<size_t>());
        if(this->keepHashSets_)
        {
            this->sentDataSet.emplace_back(PointsSet());
        }
        if(this->bitsetMode_)
        {
            this->sentDataBitset_.emplace_back(this->pointCount_);
            this->registerRankSlot(rank, newSlot);
        }
    }
};

#endif // MADVORO_WITH_MPI

#endif // SENT_CONTAINER_HPP