// A rank's ghost searches of other ranks: what it sent and received, and to and from which ranks
#ifndef MADVORO_GHOSTS_GHOST_EXCHANGE_HPP
#define MADVORO_GHOSTS_GHOST_EXCHANGE_HPP

#ifdef MADVORO_WITH_MPI

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <memory>
#include <utility>
#include <vector>
#include <mpi.h>

#include "range/FlatOctTreeFinder.hpp"
#include "range/SmallRangeAgent.hpp"
#include "range/BigRangeAgent.hpp"
#include "utils/HostLoops.hpp"

namespace MadVoro
{

template <typename PointT>
class GhostExchange
{
public:
    // other ranks' searches are answered from the rank's points (in `finder`); the rank sent `alreadySent` and received from `alreadyReceived` before
    GhostExchange(const FlatOctTreeFinder<PointT> *finder, const std::vector<PointT> &points, const std::shared_ptr<EnvironmentAgent<PointT>> &envAgent, const SentPointsContainer &alreadySent, std::vector<int> alreadyReceived, const MPI_Comm &comm)
        : finder(finder), envAgent(envAgent), sent(alreadySent.getSentProc(), alreadySent.getSentData(), points.size()), alreadyReceived(std::move(alreadyReceived)), bigAgent(this->finder, envAgent, sent, comm), smallAgent(this->finder, envAgent, sent, comm)
    {
        MPI_Comm_rank(comm, &this->rank);
        this->AnswerOnThreads();
    }

    GhostExchange(const GhostExchange &) = delete;
    GhostExchange &operator=(const GhostExchange &) = delete;

    //! \brief Whether another rank's domain meets a search's sphere
    template <typename Query>
    bool ReachesOtherRanks(const Query &query) const
    {
        for(int otherRank : this->envAgent->getIntersectingRanks(PointT(query.center.x, query.center.y, query.center.z), query.radius))
        {
            if(otherRank != this->rank)
            {
                return true;
            }
        }
        return false;
    }

    //! \brief One round's searches, answered by the ranks they reach (and other ranks' searches answered)
    QueryBatchInfo<BigRangeQueryData<PointT>, PointT> Exchange(const std::vector<BigRangeQueryData<PointT>> &queries, std::uint16_t directFanoutLimit = 0)
    {
        QueryBatchInfo<BigRangeQueryData<PointT>, PointT> batch = this->bigAgent.runBatch(queries, directFanoutLimit);
        this->AddReceived(this->bigAgent.getRecvProc(), this->bigAgent.getRecvPoints(), batch.result.size());
        return batch;
    }

    QueryBatchInfo<SmallRangeQueryData<PointT>, PointT> Exchange(const std::vector<SmallRangeQueryData<PointT>> &queries)
    {
        QueryBatchInfo<SmallRangeQueryData<PointT>, PointT> batch = this->smallAgent.runBatch(queries);
        this->AddReceived(this->smallAgent.getRecvProc(), this->smallAgent.getRecvPoints(), batch.result.size());
        return batch;
    }

    //! \brief The ranks the exchanges received from, and the points of each (positions among all the received points, in the order they came)
    const std::vector<int> &ReceivedFrom(void) const
    {
        return this->receivedFrom;
    }

    const std::vector<std::vector<std::size_t>> &ReceivedPoints(void) const
    {
        return this->receivedPoints;
    }

    //! \brief The ranks the rank sent points to, and the points (indices among the rank's points)
    const std::vector<int> &SentTo(void) const
    {
        return this->sent.getSentProc();
    }

    const std::vector<std::vector<std::size_t>> &SentPoints(void) const
    {
        return this->sent.getSentData();
    }

    //! \brief Every rank the rank received from, before the exchanges and in them
    std::vector<std::vector<int>> AllReceivedFrom(void) const
    {
        return {this->alreadyReceived, this->receivedFrom};
    }

    void SetBatchTrace(QueryBatchTrace *bigTrace, QueryBatchTrace *smallTrace)
    {
        this->bigAgent.SetBatchTrace(bigTrace);
        this->smallAgent.SetBatchTrace(smallTrace);
    }

    const BigRangeAgent<PointT> &GetBigAgent(void) const
    {
        return this->bigAgent;
    }

    const std::vector<std::uint8_t> &LastBigBatchPruned(void) const
    {
        return this->bigAgent.GetLastBatchPruned();
    }

    const SmallRangeAgent<PointT> &GetSmallAgent(void) const
    {
        return this->smallAgent;
    }

    const std::vector<std::vector<std::size_t>> &LastSmallRecvPoints(void) const
    {
        return this->smallAgent.getRecvPoints();
    }

private:
    // Other ranks' searches are answered on the host threads (each rank's on one) if MPI allows threads while this
    // thread calls it; they call no MPI
    void AnswerOnThreads(void)
    {
        int threadLevel;
        MPI_Query_thread(&threadLevel);
        if(threadLevel >= MPI_THREAD_FUNNELED)
        {
            this->bigAgent.setParallelFor(build_loops::Ghosts);
            this->smallAgent.setParallelFor(build_loops::Ghosts);
            return;
        }
        if(static bool warned = false; this->rank == 0 and not warned)
        {
            warned = true;
            std::cout << "MadVoro: MPI was initialized without threads (MPI_Init_thread with MPI_THREAD_FUNNELED or above), so other ranks' searches are answered on one thread" << std::endl;
        }
    }

    // a batch's received points (positions in its result), by the ranks that sent them
    void AddReceived(const std::vector<int> &from, const std::vector<std::vector<std::size_t>> &fromPoints, std::size_t batchSize)
    {
        for(std::size_t i = 0; i < from.size(); ++i)
        {
            const std::size_t r = std::find(this->receivedFrom.begin(), this->receivedFrom.end(), from[i]) - this->receivedFrom.begin();
            if(r == this->receivedFrom.size())
            {
                this->receivedFrom.push_back(from[i]);
                this->receivedPoints.emplace_back();
            }
            for(const std::size_t &point : fromPoints[i])
            {
                this->receivedPoints[r].push_back(this->receivedNum + point);
            }
        }
        this->receivedNum += batchSize;
    }

    const FlatOctTreeFinder<PointT> *finder;
    std::shared_ptr<EnvironmentAgent<PointT>> envAgent;
    int rank = 0;
    SentPointsContainer sent;
    std::vector<int> alreadyReceived;
    std::vector<int> receivedFrom;
    std::vector<std::vector<std::size_t>> receivedPoints;
    std::size_t receivedNum = 0;
    BigRangeAgent<PointT> bigAgent;
    SmallRangeAgent<PointT> smallAgent;
};

} // namespace MadVoro

#endif // MADVORO_WITH_MPI

#endif // MADVORO_GHOSTS_GHOST_EXCHANGE_HPP
