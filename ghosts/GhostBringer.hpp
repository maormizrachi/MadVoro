// Brings the ghost points of a rank's meshes (one, or its thread subdomains'), round by round
#ifndef MADVORO_GHOSTS_GHOST_BRINGER_HPP
#define MADVORO_GHOSTS_GHOST_BRINGER_HPP

#include <algorithm>
#include <array>
#include <cassert>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <limits>
#include <type_traits>
#include <utility>
#include <vector>

#include "PartialBuildTrace.hpp"
#include "ghosts/GhostSearch.hpp"
#include "ghosts/GhostExchange.hpp"

namespace MadVoro
{

//! \brief A mesh and its ghost search
template <typename PointT>
struct GhostDomain
{
    GhostSearch<PointT> *search;
    GhostSearchMesh<PointT> *mesh;
};

//! \brief What becomes of the points other ranks send
template <typename PointT>
class GhostReceiver
{
public:
    virtual ~GhostReceiver() = default;

    //! \brief Whether the points are kept for the meshes to take (by index among all the rank's points), rather than added at once
    virtual bool Pooled(void) const = 0;

    //! \brief Points other ranks sent (in one exchange); returns the first one's index among all the rank's points (when pooled)
    virtual std::size_t Receive(const std::vector<PointT> &points) = 0;
};

//! \brief A receiver of functions
template <typename PointT>
class FunctionGhostReceiver : public GhostReceiver<PointT>
{
public:
    using ReceiveFunction = std::function<std::size_t(const std::vector<PointT> &)>;

    FunctionGhostReceiver(bool pooled, ReceiveFunction receive) : pooled(pooled), receive(std::move(receive))
    {
    }

    bool Pooled(void) const override
    {
        return this->pooled;
    }

    std::size_t Receive(const std::vector<PointT> &points) override
    {
        return this->receive(points);
    }

private:
    bool pooled;
    ReceiveFunction receive;
};

namespace ghost_detail
{
    struct FinishRoundCounts
    {
        std::size_t selfPointsInserted = 0;
        std::size_t mirrorsInserted = 0;
        double selfSeconds = 0.0;
        double mirrorsSeconds = 0.0;
        double endRoundSeconds = 0.0;
    };

    // The end of a domain's round: the points other ranks sent for it, then those it finds among the rank's points, then its mirrors
    template <typename PointT>
    FinishRoundCounts FinishGhostRound(GhostDomain<PointT> &domain, bool recordTiming = false)
    {
        FinishRoundCounts counts;
        GhostSearch<PointT> &search = *domain.search;
        GhostSearchMesh<PointT> &mesh = *domain.mesh;
        if(search.NothingToSearch())
        {
            return counts;
        }
        // big searches' points, then small ones' (the order decides the Delaunay of degenerate points)
        for(std::vector<std::size_t> &indices : search.TakeRemoteAnswers())
        {
            std::sort(indices.begin(), indices.end());
            std::vector<std::pair<std::size_t, PointT>> received;
            for(const std::size_t &pointIdxInAll : indices)
            {
                if(search.MarkBrought(pointIdxInAll))
                {
                    received.emplace_back(pointIdxInAll, PointT());
                }
            }
            mesh.AddRankPoints(received);
        }
        std::chrono::steady_clock::time_point t0;
        if(recordTiming)
        {
            t0 = std::chrono::steady_clock::now();
        }
        if(search.CanFindLocalPoints(mesh.RankPointsNum()))
        {
            const std::vector<std::pair<std::size_t, PointT>> direct = search.SearchLocally(LocalSearch::Direct);
            counts.selfPointsInserted += direct.size();
            mesh.AddRankPoints(direct);
        }
        else
        {
            search.CheckNothingLocally(LocalSearch::Direct);
        }
        const std::vector<std::pair<std::size_t, PointT>> images = search.SearchLocally(LocalSearch::Images);
        if(not images.empty())
        {
            counts.selfPointsInserted += images.size();
            mesh.AddRankPoints(images);
        }
        if(recordTiming)
        {
            const auto t1 = std::chrono::steady_clock::now();
            counts.selfSeconds = std::chrono::duration<double>(t1 - t0).count();
            t0 = t1;
        }
        std::vector<std::pair<std::size_t, std::size_t>> mirrorSources;
        const std::vector<PointT> mirrors = search.NewMirrors(mesh, mirrorSources);
        counts.mirrorsInserted = mirrors.size();
        mesh.AddMirrors(mirrors, mirrorSources);
        if(recordTiming)
        {
            const auto t1 = std::chrono::steady_clock::now();
            counts.mirrorsSeconds = std::chrono::duration<double>(t1 - t0).count();
            t0 = t1;
        }
        search.EndRound(mesh);
        if(recordTiming)
        {
            counts.endRoundSeconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        }
        return counts;
    }

    #ifdef MADVORO_WITH_MPI
        // The domains' searches that reach other ranks (of one kind), in one exchange; returns received point count
        template <typename PointT, typename Query>
        std::size_t ExchangeGhostQueries(std::vector<GhostDomain<PointT>> &domains, GhostExchange<PointT> &exchange, GhostReceiver<PointT> &receiver, int commSize)
        {
            constexpr bool big = std::is_same_v<Query, BigRangeQueryData<PointT>>;
            const auto queriesOf = [](const GhostSearch<PointT> &search) -> const std::vector<Query> &
            {
                if constexpr(big)
                {
                    return search.BigQueries();
                }
                else
                {
                    return search.SmallQueries();
                }
            };
            std::vector<Query> queries;
            std::vector<std::pair<std::size_t, std::size_t>> origins; // (domain, search)
            for(std::size_t d = 0; d < domains.size(); ++d)
            {
                const GhostSearch<PointT> &search = *domains[d].search;
                for(const std::size_t &j : big ? search.RemoteBig() : search.RemoteSmall())
                {
                    queries.push_back(queriesOf(search)[j]);
                    if(receiver.Pooled())
                    {
                        // a cell's index is unique among the domains as its index among all the rank's points
                        queries.back().pointIdx = domains[d].mesh->AllPointIndex(queries.back().pointIdx);
                    }
                    origins.emplace_back(d, j);
                }
            }
            QueryBatchInfo<Query, PointT> batchInfo;
            if constexpr(big)
            {
                constexpr std::uint16_t PARTIAL_BIG_DIRECT_FANOUT = 8;
                bool anyPartial = false;
                for(const GhostDomain<PointT> &domain : domains)
                {
                    if(domain.search->IsPartialBuild(*domain.mesh))
                    {
                        anyPartial = true;
                        break;
                    }
                }
                batchInfo = exchange.Exchange(queries, anyPartial ? PARTIAL_BIG_DIRECT_FANOUT : std::uint16_t(0));
            }
            else
            {
                batchInfo = exchange.Exchange(queries);
            }
            if constexpr(big)
            {
                if(commSize > 1 and not origins.empty())
                {
                    const std::vector<std::uint8_t> &pruned = exchange.LastBigBatchPruned();
                    if(pruned.size() == origins.size())
                    {
                        for(std::size_t id = 0; id < origins.size(); ++id)
                        {
                            if(pruned[id] != 0)
                            {
                                const auto &[d, j] = origins[id];
                                domains[d].search->MarkBigQueryPruned(j);
                            }
                        }
                    }
                    else
                    {
                        // Defensive fallback: if pruning telemetry length ever disagrees with origins,
                        // conservatively mark every remote big query pruned rather than risking early exit.
                        assert(pruned.size() == origins.size());
                        for(const auto &[d, j] : origins)
                        {
                            domains[d].search->MarkBigQueryPruned(j);
                        }
                    }
                }
            }
            else
            {
                (void)commSize;
            }
            const std::size_t receivedCount = batchInfo.result.size();
            const std::size_t first = receiver.Receive(batchInfo.result);
            if constexpr(not big)
            {
                // Full builds preserve exact total-sum semantics (0 ULP Global invariance).
                // Partial builds overflow iff an individual remote peer truncated (> PARTIAL_MAX_PEER_POINTS_TO_GET)
                // or total remote points exceed PARTIAL_MAX_REMOTE_POINTS_TO_GET: lazily inspect per-peer
                // contiguous slices in batchInfo.result ONLY when PARTIAL_MAX_PEER_POINTS_TO_GET < total <= PARTIAL_MAX_REMOTE_POINTS_TO_GET.
                bool peerEndsReady = false;
                bool contiguousPeers = false;
                std::vector<std::size_t> peerEnds;
                const auto ensurePeerEnds = [&](void)
                {
                    if(peerEndsReady)
                    {
                        return;
                    }
                    peerEndsReady = true;
                    const std::vector<std::vector<std::size_t>> &peerRecv = exchange.LastSmallRecvPoints();
                    peerEnds.reserve(peerRecv.size());
                    std::size_t expected = 0;
                    contiguousPeers = true;
                    for(const std::vector<std::size_t> &slot : peerRecv)
                    {
                        if(slot.empty())
                        {
                            continue;
                        }
                        for(std::size_t k = 0; k < slot.size(); ++k)
                        {
                            if(slot[k] != expected + k)
                            {
                                contiguousPeers = false;
                                break;
                            }
                        }
                        if(not contiguousPeers)
                        {
                            break;
                        }
                        expected += slot.size();
                        peerEnds.push_back(expected);
                    }
                    if(expected != receivedCount)
                    {
                        contiguousPeers = false;
                    }
                };
                const auto maxSinglePeerCount = [&](const auto &answer) -> std::size_t
                {
                    const std::size_t total = answer.resultIndices.size();
                    if(total <= GhostSearch<PointT>::PARTIAL_MAX_PEER_POINTS_TO_GET || total > GhostSearch<PointT>::PARTIAL_MAX_REMOTE_POINTS_TO_GET)
                    {
                        return total;
                    }
                    ensurePeerEnds();
                    if(not contiguousPeers || peerEnds.empty())
                    {
                        return total;
                    }
                    std::size_t maxCount = 0;
                    std::size_t peerIdx = 0;
                    std::size_t curPeer = std::numeric_limits<std::size_t>::max();
                    std::size_t curCount = 0;
                    bool monotonic = true;
                    std::size_t prevIdx = 0;
                    for(const std::size_t idx : answer.resultIndices)
                    {
                        if(curCount > 0 && idx < prevIdx)
                        {
                            monotonic = false;
                            break;
                        }
                        prevIdx = idx;
                        while(peerIdx < peerEnds.size() && idx >= peerEnds[peerIdx])
                        {
                            ++peerIdx;
                        }
                        if(peerIdx >= peerEnds.size())
                        {
                            return total;
                        }
                        if(peerIdx == curPeer)
                        {
                            ++curCount;
                        }
                        else
                        {
                            maxCount = std::max(maxCount, curCount);
                            curPeer = peerIdx;
                            curCount = 1;
                        }
                    }
                    if(monotonic)
                    {
                        return std::max(maxCount, curCount);
                    }
                    maxCount = 0;
                    std::vector<std::size_t> counts(peerEnds.size(), 0);
                    for(const std::size_t idx : answer.resultIndices)
                    {
                        const auto it = std::upper_bound(peerEnds.begin(), peerEnds.end(), idx);
                        if(it == peerEnds.end())
                        {
                            return total;
                        }
                        const std::size_t p = static_cast<std::size_t>(it - peerEnds.begin());
                        maxCount = std::max(maxCount, ++counts[p]);
                    }
                    return maxCount;
                };
                for(const auto &answer : batchInfo.queriesAnswers)
                {
                    const auto &[d, j] = origins[answer.id];
                    GhostSearch<PointT> &search = *domains[d].search;
                    const bool isPartial = search.IsPartialBuild(*domains[d].mesh);
                    const std::size_t cell = queriesOf(search)[j].pointIdx;
                    if(not isPartial)
                    {
                        search.CountSmallRemote(cell, answer.finalResults.size(), 0, false);
                    }
                    else
                    {
                        const std::size_t total = answer.resultIndices.size();
                        const std::size_t maxPeer = (total > GhostSearch<PointT>::PARTIAL_MAX_PEER_POINTS_TO_GET && total <= GhostSearch<PointT>::PARTIAL_MAX_REMOTE_POINTS_TO_GET)
                            ? maxSinglePeerCount(answer)
                            : 0;
                        search.CountSmallRemote(cell, total, maxPeer, true);
                    }
                }
            }
            if(not receiver.Pooled())
            {
                if constexpr(big)
                {
                    for(const auto &answer : batchInfo.queriesAnswers)
                    {
                        const auto &[d, j] = origins[answer.id];
                        domains[d].search->CountFound(true, queriesOf(*domains[d].search)[j].pointIdx, answer.finalResults.size());
                    }
                }
                return receivedCount;
            }
            // the received points follow `first` in the batch's order
            for(const auto &answer : batchInfo.queriesAnswers)
            {
                if(answer.resultIndices.empty())
                {
                    continue;
                }
                std::vector<std::size_t> points;
                for(const std::size_t &index : answer.resultIndices)
                {
                    points.push_back(first + index);
                }
                const auto &[d, j] = origins[answer.id];
                domains[d].search->AddRemoteAnswer(big, j, std::move(points));
            }
            return receivedCount;
        }
    #endif // MADVORO_WITH_MPI
} // namespace ghost_detail

/** \brief Brings the domains' ghost points until no domain, on any rank, searches; returns the rounds. `forEach(count, task)` runs a task for each domain (e.g. in parallel). `exchange` (or null) searches other ranks; `receiver` takes what they send. */
#ifdef MADVORO_WITH_MPI
    template <typename PointT, typename ForEach>
    std::size_t BringGhosts(std::vector<GhostDomain<PointT>> &domains, GhostExchange<PointT> *exchange, GhostReceiver<PointT> *receiver, const MPI_Comm &comm, const ForEach &forEach, std::array<std::size_t, 2> *skippedBatches = nullptr, std::vector<PartialBuildTraceDetail::RoundRecord> *traceRounds = nullptr)
#else // MADVORO_WITH_MPI
    template <typename PointT, typename ForEach>
    std::size_t BringGhosts(std::vector<GhostDomain<PointT>> &domains, const ForEach &forEach, std::array<std::size_t, 2> *skippedBatches = nullptr, std::vector<PartialBuildTraceDetail::RoundRecord> *traceRounds = nullptr)
#endif // MADVORO_WITH_MPI
{
    int size = 1;
    #ifdef MADVORO_WITH_MPI
        if(exchange != nullptr)
        {
            MPI_Comm_size(comm, &size);
        }
    #endif // MADVORO_WITH_MPI
    if(skippedBatches != nullptr)
    {
        *skippedBatches = {0, 0};
    }
    const bool tracing = (traceRounds != nullptr);
    std::size_t rounds = 0;
    std::vector<char> searching(domains.size(), 0);
    std::vector<ghost_detail::FinishRoundCounts> finishCounts(domains.size());
    // MADVORO_GHOST_TIMING=1: each round's phases (the slowest rank's and rank 0's) and searches, printed by rank 0
    static const bool timing = std::getenv("MADVORO_GHOST_TIMING") != nullptr;
    constexpr int PHASES = 5;
    std::vector<double> phaseTimes;
    std::vector<double> searches;
    auto mark = std::chrono::steady_clock::now();
    const auto lap = [&](void)
    {
        const auto now = std::chrono::steady_clock::now();
        const double seconds = std::chrono::duration<double>(now - mark).count();
        mark = now;
        return seconds;
    };
    const auto report = [&](void)
    {
        if(not timing)
        {
            return;
        }
        std::vector<double> slowest(phaseTimes.size()), total(searches.size());
        int rank = 0;
        #ifdef MADVORO_WITH_MPI
            if(exchange != nullptr)
            {
                MPI_Comm_rank(comm, &rank);
                MPI_Reduce(phaseTimes.data(), slowest.data(), static_cast<int>(phaseTimes.size()), MPI_DOUBLE, MPI_MAX, 0, comm);
                MPI_Reduce(searches.data(), total.data(), static_cast<int>(searches.size()), MPI_DOUBLE, MPI_SUM, 0, comm);
            }
            else
            {
                slowest = phaseTimes;
                total = searches;
            }
        #else // MADVORO_WITH_MPI
            slowest = phaseTimes;
            total = searches;
        #endif // MADVORO_WITH_MPI
        if(rank != 0)
        {
            return;
        }
        double sums[PHASES] = {0, 0, 0, 0, 0};
        for(std::size_t r = 0; r < rounds; ++r)
        {
            const double *t = &slowest[r * PHASES];
            const double *own = &phaseTimes[r * PHASES];
            std::printf("Ghost round %zu: slowest prepare %.4f big %.4f small %.4f finish %.4f wait %.4f | rank 0 %.4f %.4f %.4f %.4f %.4f | searches small %.0f (to other ranks %.0f) big %.0f (to other ranks %.0f)\n", r, t[0], t[1], t[2], t[3], t[4], own[0], own[1], own[2], own[3], own[4], total[r * 4], total[r * 4 + 1], total[r * 4 + 2], total[r * 4 + 3]);
            for(int k = 0; k < PHASES; ++k)
            {
                sums[k] += t[k];
            }
        }
        std::printf("Ghost rounds %zu: slowest prepare %.4f big %.4f small %.4f finish %.4f wait %.4f s\n", rounds, sums[0], sums[1], sums[2], sums[3], sums[4]);
    };
    #ifdef MADVORO_WITH_MPI
        std::size_t prevBigCache = 0, prevOwnerEvals = 0, prevLeafEvals = 0;
        double prevDistS = 0.0, prevIndexBuildS = 0.0;
        QueryBatchTrace bigBatchTrace, smallBatchTrace;
        if(tracing and exchange != nullptr)
        {
            exchange->SetBatchTrace(&bigBatchTrace, &smallBatchTrace);
        }
    #endif // MADVORO_WITH_MPI
    #ifdef MADVORO_WITH_MPI
        forEach(domains.size(), [&](std::size_t d) { domains[d].search->PrePassLocal(*domains[d].mesh, exchange); });
    #else // MADVORO_WITH_MPI
        forEach(domains.size(), [&](std::size_t d) { domains[d].search->PrePassLocal(*domains[d].mesh); });
    #endif // MADVORO_WITH_MPI
    while(true)
    {
        const auto roundStart = std::chrono::steady_clock::now();
        PartialBuildTraceDetail::RoundRecord traceRec{};
        if(tracing)
        {
            namespace Rf = PartialBuildTraceDetail::RoundField;
            traceRec[Rf::RoundsAggregated] = 1.0;
            for(const GhostDomain<PointT> &domain : domains)
            {
                traceRec[Rf::SmallPoints] += static_cast<double>(domain.search->SmallCount());
                traceRec[Rf::LargePoints] += static_cast<double>(domain.search->LargeCount());
            }
        }
        rounds++;
        lap();
        #ifdef MADVORO_WITH_MPI
            forEach(domains.size(), [&](std::size_t d) { searching[d] = domains[d].search->PrepareRound(*domains[d].mesh, exchange) ? 1 : 0; });
        #else // MADVORO_WITH_MPI
            forEach(domains.size(), [&](std::size_t d) { searching[d] = domains[d].search->PrepareRound(*domains[d].mesh) ? 1 : 0; });
        #endif // MADVORO_WITH_MPI
        double round[PHASES] = {lap(), 0, 0, 0, 0};
        std::size_t localRemoteSmall = 0, localRemoteBig = 0;
        if(timing or tracing)
        {
            double small = 0, smallRemote = 0, big = 0, bigRemote = 0;
            for(const GhostDomain<PointT> &domain : domains)
            {
                small += domain.search->SmallQueries().size();
                big += domain.search->BigQueries().size();
                #ifdef MADVORO_WITH_MPI
                    smallRemote += domain.search->RemoteSmall().size();
                    bigRemote += domain.search->RemoteBig().size();
                #endif // MADVORO_WITH_MPI
            }
            if(timing)
            {
                searches.insert(searches.end(), {small, smallRemote, big, bigRemote});
            }
            if(tracing)
            {
                namespace Rf = PartialBuildTraceDetail::RoundField;
                traceRec[Rf::CreateBatchesS] = round[0];
                traceRec[Rf::SmallQueries] = small;
                traceRec[Rf::BigQueries] = big;
            }
        }
        #ifdef MADVORO_WITH_MPI
            for(const GhostDomain<PointT> &domain : domains)
            {
                localRemoteSmall += domain.search->RemoteSmall().size();
                localRemoteBig += domain.search->RemoteBig().size();
            }
        #endif // MADVORO_WITH_MPI
        int finished = std::none_of(searching.begin(), searching.end(), [](char c) { return c != 0; }) ? 1 : 0;
        #ifdef MADVORO_WITH_MPI
            int globalVote[3] = {finished, (localRemoteSmall > 0) ? 1 : 0, (localRemoteBig > 0) ? 1 : 0};
            if(exchange != nullptr)
            {
                const int localVote[3] = {finished, (localRemoteSmall > 0) ? 1 : 0, (localRemoteBig > 0) ? 1 : 0};
                MPI_Allreduce(localVote, globalVote, 3, MPI_INT, MPI_SUM, comm);
                finished = globalVote[0];
                round[4] = lap();
                if(tracing)
                {
                    traceRec[PartialBuildTraceDetail::RoundField::VoteWaitS] = round[4];
                }
                if(finished == size)
                {
                    if(timing)
                    {
                        phaseTimes.insert(phaseTimes.end(), round, round + PHASES);
                    }
                    if(tracing)
                    {
                        traceRec[PartialBuildTraceDetail::RoundField::RoundS] =
                            std::chrono::duration<double>(std::chrono::steady_clock::now() - roundStart).count();
                        PartialBuildTraceDetail::AppendRound(*traceRounds, traceRec);
                        exchange->SetBatchTrace(nullptr, nullptr);
                    }
                    report();
                    return rounds;
                }
                if(globalVote[2] > 0)
                {
                    const std::size_t recBig = ghost_detail::ExchangeGhostQueries<PointT, BigRangeQueryData<PointT>>(domains, *exchange, *receiver, size);
                    round[1] = lap();
                    if(tracing)
                    {
                        namespace Rf = PartialBuildTraceDetail::RoundField;
                        traceRec[Rf::BigBatchRun] = 1.0;
                        traceRec[Rf::RemoteBigPointsInserted] = static_cast<double>(recBig);
                        traceRec[Rf::BigBatchBase + PartialBuildTraceDetail::BatchField::BatchS] = round[1];
                        PartialBuildTraceDetail::AddBatchTrace(traceRec, Rf::BigBatchBase, bigBatchTrace);
                    }
                }
                else if(skippedBatches != nullptr)
                {
                    ++(*skippedBatches)[0];
                }
                if(globalVote[1] > 0)
                {
                    const std::size_t recSmall = ghost_detail::ExchangeGhostQueries<PointT, SmallRangeQueryData<PointT>>(domains, *exchange, *receiver, size);
                    round[2] = lap();
                    if(tracing)
                    {
                        namespace Rf = PartialBuildTraceDetail::RoundField;
                        traceRec[Rf::SmallBatchRun] = 1.0;
                        traceRec[Rf::RemoteSmallPointsInserted] = static_cast<double>(recSmall);
                        traceRec[Rf::SmallBatchBase + PartialBuildTraceDetail::BatchField::BatchS] = round[2];
                        PartialBuildTraceDetail::AddBatchTrace(traceRec, Rf::SmallBatchBase, smallBatchTrace);
                    }
                }
                else if(skippedBatches != nullptr)
                {
                    ++(*skippedBatches)[1];
                }
            }
        #endif // MADVORO_WITH_MPI
        if(finished == size)
        {
            if(timing)
            {
                phaseTimes.insert(phaseTimes.end(), round, round + PHASES);
            }
            if(tracing)
            {
                traceRec[PartialBuildTraceDetail::RoundField::RoundS] =
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - roundStart).count();
                PartialBuildTraceDetail::AppendRound(*traceRounds, traceRec);
                #ifdef MADVORO_WITH_MPI
                    if(exchange != nullptr)
                    {
                        exchange->SetBatchTrace(nullptr, nullptr);
                    }
                #endif // MADVORO_WITH_MPI
            }
            report();
            return rounds;
        }
        forEach(domains.size(), [&](std::size_t d) { finishCounts[d] = ghost_detail::FinishGhostRound(domains[d], tracing); });
        round[3] = lap();
        if(timing)
        {
            phaseTimes.insert(phaseTimes.end(), round, round + PHASES);
        }
        if(tracing)
        {
            namespace Rf = PartialBuildTraceDetail::RoundField;
            for(std::size_t d = 0; d < domains.size(); ++d)
            {
                traceRec[Rf::SelfPointsInserted] += static_cast<double>(finishCounts[d].selfPointsInserted);
                traceRec[Rf::MirrorPointsInserted] += static_cast<double>(finishCounts[d].mirrorsInserted);
                traceRec[Rf::SelfSmallSearchS] += finishCounts[d].selfSeconds;
                traceRec[Rf::MirrorsS] += finishCounts[d].mirrorsSeconds;
                traceRec[Rf::DetermineNextS] += finishCounts[d].endRoundSeconds;
                traceRec[Rf::Overflows] += static_cast<double>(domains[d].search->LastRoundOverflows());
                traceRec[Rf::GrowthSteps] += static_cast<double>(domains[d].search->LastRoundGrowthSteps());
                traceRec[Rf::FinishedPoints] += static_cast<double>(domains[d].search->LastRoundFinishedPoints());
            }
            #ifdef MADVORO_WITH_MPI
                if(exchange != nullptr)
                {
                    const auto &talk = exchange->GetBigAgent().GetTalkAgent();
                    const std::size_t curCache = exchange->GetBigAgent().GetClosestRanksCacheSize();
                    const std::size_t curOwners = talk.GetOwnerEvaluations();
                    const std::size_t curLeaves = talk.GetLeafEvaluations();
                    const double curDist = talk.GetDistanceSeconds();
                    const double curIndex = talk.GetIndexBuildSeconds();
                    traceRec[Rf::BigCacheMisses] = static_cast<double>(curCache - prevBigCache);
                    traceRec[Rf::BigOwnerEvals] = static_cast<double>(curOwners - prevOwnerEvals);
                    traceRec[Rf::BigLeafEvals] = static_cast<double>(curLeaves - prevLeafEvals);
                    traceRec[Rf::BigDistanceS] = curDist - prevDistS;
                    traceRec[Rf::BigIndexBuildS] = curIndex - prevIndexBuildS;
                    prevBigCache = curCache;
                    prevOwnerEvals = curOwners;
                    prevLeafEvals = curLeaves;
                    prevDistS = curDist;
                    prevIndexBuildS = curIndex;
                }
            #endif // MADVORO_WITH_MPI
            traceRec[Rf::RoundS] = std::chrono::duration<double>(std::chrono::steady_clock::now() - roundStart).count();
            PartialBuildTraceDetail::AppendRound(*traceRounds, traceRec);
        }
    }
}

} // namespace MadVoro

#endif // MADVORO_GHOSTS_GHOST_BRINGER_HPP
