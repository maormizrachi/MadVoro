#ifndef SMALL_RANGE_AGENT_HPP
#define SMALL_RANGE_AGENT_HPP

#include "finders/RangeFinder.hpp"
#include "finders/utils/IndexedVector.hpp"
#include "exception/MadVoroException.hpp"
#ifdef MADVORO_WITH_MPI
    #include <MeshDecomposer3D/environment/EnvironmentAgent.hpp>
    #include <MeshDecomposer3D/environment/hilbert/HilbertTreeEnvAgent.hpp>
    #include <mpi_utils/queryAgent/BusyWaitQueryAgent.hpp>
    #include <mpi_utils/queryAgent/ThreePhasesQueryAgent.hpp>
    #include <mpi_utils/queryAgent/WaitUntilAnsweredQueryAgent.hpp>
    #include <mpi_utils/queryAgent/BuffersManagerQueryAgent.hpp>
    #include <mpi_utils/queryAgent/thread/ThreadsQueryAgent.hpp>
    #include <MeshDecomposer3D/environment/hilbert/DistributedOctEnvAgent.hpp> 
    #include <mpi_utils/serialize/Serializer.hpp>
    #include "SentPointsContainer.hpp"
#endif // MADVORO_WITH_MPI

#include "RangeQueryData.h"
#include "FlatOctTreeFinder.hpp"
#include "ParallelAnswers.hpp"
#include <array>

template <typename PointT>
struct SmallRangeQueryData : public RangeQueryData<PointT>
{
    using coord_type = typename PointT::coord_type;

    size_t maxPointsToGet;

    friend inline std::ostream &operator<<(std::ostream &stream, const SmallRangeQueryData &query)
    {
        return stream << "[SMALL, max points is " << query.maxPointsToGet << ", sphere is (center = " << query.center << ", r = " << query.radius << ")]";
    }

    friend inline std::istream &operator>>(std::istream &stream, SmallRangeQueryData &query)
    {
        return stream >> query.maxPointsToGet >> query.center >> query.radius;
    }

    SmallRangeQueryData(size_t pointIdx, const PointT &center, coord_type radius, size_t maxPointsToGet):
        RangeQueryData<PointT>(pointIdx, center, radius), maxPointsToGet(maxPointsToGet)
    {};

    SmallRangeQueryData(): RangeQueryData<PointT>(), maxPointsToGet(0){};
    
    #ifdef MADVORO_WITH_MPI
        force_inline size_t dump(Serializer *serializer) const override
        {
            size_t bytes = 0;
            bytes += serializer->insert(this->pointIdx);
            bytes += serializer->insert(this->center);
            bytes += serializer->insert(this->radius);
            bytes += DumpImageTranslation(serializer, this->imageTranslation);
            bytes += serializer->insert(this->maxPointsToGet);
            return bytes;
        }

        force_inline size_t load(const Serializer *serializer, std::size_t byteOffset) override
        {
            size_t bytes = 0;
            bytes += serializer->extract(this->pointIdx, byteOffset);
            bytes += serializer->extract(this->center, byteOffset + bytes);
            bytes += serializer->extract(this->radius, byteOffset + bytes);
            bytes += LoadImageTranslation(serializer, byteOffset + bytes, this->imageTranslation);
            bytes += serializer->extract(this->maxPointsToGet, byteOffset + bytes);
            return bytes;
        }
    #endif // MADVORO_WITH_MPI
};

/**
 * The range agent is responsible for running batches of range queries. A batch is a collection of queries, and a range query is an instance of the `SmallRangeQueryData` class, containing a point and a requested radius.
 * The range agent switches between roles - sending queries, receiving answers, and answering for incoming queries. It also supports duplications removal, and returns the results rearranged by processes (what are the points that were received from each one, and what points I sent to each one).
 * In order to answer for incoming requests, a range finder is required. A range finder is an object which holds a list of points, and can answer for range queries.
*/
template <typename PointT>
class SmallRangeAgent
{
    using coord_type = typename PointT::coord_type;

private:
    class SmallRangeAnswerAgent
        #ifdef MADVORO_WITH_MPI
            : public AnswerAgent<SmallRangeQueryData<PointT>, PointT>
        #endif // MADVORO_WITH_MPI
    {
        friend class RangeAgent;

    public:
        #ifdef MADVORO_WITH_MPI
            SmallRangeAnswerAgent(const RangeFinder<PointT> *rangeFinder,
                                  SentPointsContainer &pointsContainer,
                                  const MPI_Comm &comm = MPI_COMM_WORLD):
                pointsContainer(pointsContainer),
                rangeFinder(rangeFinder),
                flatFinder_(dynamic_cast<const MadVoro::FlatOctTreeFinder<PointT> *>(rangeFinder))
            { (void)comm; }
        #else // MADVORO_WITH_MPI
            explicit SmallRangeAnswerAgent(const RangeFinder<PointT> *rangeFinder):
                rangeFinder(rangeFinder),
                flatFinder_(dynamic_cast<const MadVoro::FlatOctTreeFinder<PointT> *>(rangeFinder))
            {}
        #endif // MADVORO_WITH_MPI

        // the query's points that `ignore` does not have (at most maxPointsToGet)
        std::vector<size_t> Find(const SmallRangeQueryData<PointT> &query, const std::unordered_set<size_t> &ignore) const
        {
            return this->rangeFinder->range(PointT(query.center.x, query.center.y, query.center.z), query.radius, query.maxPointsToGet, ignore);
        }

        std::vector<size_t> FindBitset(const SmallRangeQueryData<PointT> &query, const MadVoro::DensePointBitset &ignore) const
        {
            std::vector<size_t> out;
            const MadVoro::DensePointBitset *ignorePtr = (ignore.Size() == 0) ? nullptr : &ignore;
            this->flatFinder_->RangeWithBitset(
                PointT(query.center.x, query.center.y, query.center.z),
                query.radius, query.maxPointsToGet, ignorePtr, out);
            return out;
        }

        // the answers to the rank's own queries, as one after the other would
        std::vector<std::vector<size_t>> selfBatchAnswer(const std::vector<SmallRangeQueryData<PointT>> &queries, std::array<std::unordered_set<size_t>, NUM_IMAGE_CODES> &ignoreSets)
        {
            return range_detail::ParallelAnswers(queries.size(),
                [&](std::size_t i, const std::unordered_set<size_t> &ignore) { return this->Find(queries[i], ignore); },
                [&](std::size_t i) -> std::unordered_set<size_t> & { return ignoreSets[ImageCode(queries[i].imageTranslation)]; },
                [&](std::size_t i) { return queries[i].maxPointsToGet; },
                [](std::size_t, std::vector<size_t> &found, std::unordered_set<size_t> &ignore)
                {
                    ignore.insert(found.begin(), found.end());
                });
        }

        std::vector<std::vector<size_t>> selfBatchAnswerBitset(
            const std::vector<SmallRangeQueryData<PointT>> &queries,
            std::array<MadVoro::DensePointBitset, NUM_IMAGE_CODES> &ignoreBitsets,
            size_t pointCount)
        {
            return range_detail::ParallelAnswers(queries.size(),
                [&](std::size_t i, const MadVoro::DensePointBitset &ignore) { return this->FindBitset(queries[i], ignore); },
                [&](std::size_t i) -> MadVoro::DensePointBitset & { return ignoreBitsets[ImageCode(queries[i].imageTranslation)]; },
                [&](std::size_t i) { return queries[i].maxPointsToGet; },
                [pointCount](std::size_t, std::vector<size_t> &found, MadVoro::DensePointBitset &ignore)
                {
                    if(!found.empty())
                    {
                        if(ignore.Size() == 0)
                        {
                            ignore.Reset(pointCount);
                        }
                        for(const size_t idx : found)
                        {
                            ignore.Set(idx);
                        }
                    }
                });
        }

        #ifdef MADVORO_WITH_MPI
            std::vector<PointT> answer(const SmallRangeQueryData<PointT> &query, int _rank) override
            {
                const PointT center(query.center.x, query.center.y, query.center.z);
                const int code = ImageCode(query.imageTranslation);
                std::vector<PointT> result;
                if(this->flatFinder_ != nullptr)
                {
                    thread_local std::vector<size_t> queryIndicesScratch;
                    thread_local std::vector<size_t> addedIndicesScratch;
                    const MadVoro::DensePointBitset *ignore =
                        this->pointsContainer.getSentBitsetRank(_rank, code);
                    this->flatFinder_->RangeWithBitset(
                        center, query.radius, query.maxPointsToGet, ignore, queryIndicesScratch);
                    this->pointsContainer.addPointsAsSentBitset(
                        _rank, queryIndicesScratch, addedIndicesScratch, code);
                    result.reserve(addedIndicesScratch.size());
                    for(const size_t pointIdx : addedIndicesScratch)
                    {
                        const PointT &pt = this->flatFinder_->getPoint(pointIdx);
                        result.push_back((code == ZERO_IMAGE_CODE) ? pt : (pt + query.imageTranslation));
                    }
                    return result;
                }
                std::unordered_set<size_t> ignoreSet;
                if(const MadVoro::DensePointBitset *ignore = this->pointsContainer.getSentBitsetRank(_rank, code))
                {
                    for(size_t idx : this->pointsContainer.getSentDataRank(_rank))
                    {
                        if(ignore->Test(idx))
                        {
                            ignoreSet.insert(idx);
                        }
                    }
                }
                const std::vector<size_t> indicesResult = this->pointsContainer.addPointsAsSent(_rank, this->Find(query, ignoreSet), code);
                result.reserve(indicesResult.size());
                for(const size_t &pointIdx : indicesResult)
                {
                    const PointT &pt = this->rangeFinder->getPoint(pointIdx);
                    result.push_back((code == ZERO_IMAGE_CODE) ? pt : (pt + query.imageTranslation));
                }
                return result;
            }

            // (see AnswerAgent)
            void beforeAnsweringRanks(const std::vector<int> &ranks) override { this->pointsContainer.addRanksBeforeAnswering(ranks); }
            void afterAnsweringRanks(const std::vector<int> &ranksGivenPoints) override { this->pointsContainer.keepRanksGivenPoints(ranksGivenPoints); }
        #endif // MADVORO_WITH_MPI

    private:
        #ifdef MADVORO_WITH_MPI
            SentPointsContainer &pointsContainer;
        #endif // MADVORO_WITH_MPI
        const RangeFinder<PointT> *rangeFinder = nullptr;
        const MadVoro::FlatOctTreeFinder<PointT> *flatFinder_ = nullptr;
    };
    
    #ifdef MADVORO_WITH_MPI
        class SmallRangeTalkAgent : public TalkAgent<SmallRangeQueryData<PointT>>
        {
        public:
            template<typename K, typename V>
            using _map = boost::container::flat_map<K, V>;

            SmallRangeTalkAgent(const std::shared_ptr<EnvironmentAgent<PointT>> envAgent,         
                            #ifdef MADVORO_WITH_MPI
                                const MPI_Comm &comm = MPI_COMM_WORLD
                            #endif // MADVORO_WITH_MPI
                            ): envAgent(envAgent)
            {
                #ifdef MADVORO_WITH_MPI
                    MPI_Comm_rank(comm, &this->rank);
                    MPI_Comm_size(comm, &this->size);
                #else
                    this->rank = 0;
                    this->size = 1;
                #endif // MADVORO_WITH_MPI
            };

            inline typename EnvironmentAgent<PointT>::RanksSet getTalkList(const SmallRangeQueryData<PointT> &query) const override
            {
                typename EnvironmentAgent<PointT>::RanksSet intersectingRanks = this->envAgent->getIntersectingRanks(PointT(query.center.x, query.center.y, query.center.z), query.radius);
                if(intersectingRanks.empty())
                {
                    throw MadVoro::Exception::MadVoroException("In range talk agent, should not reach here: the intersecting ranks list should at least contain the rank itself");
                }
                return intersectingRanks;
            }

        private:
            const std::shared_ptr<EnvironmentAgent<PointT>> envAgent;
            int rank, size;
        };
    #endif // MADVORO_WITH_MPI

public:
    template<typename T>
    using _set = std::unordered_set<T>;

    #ifdef MADVORO_WITH_MPI
        SmallRangeAgent(const RangeFinder<PointT> *rangeFinder,
                        const std::shared_ptr<EnvironmentAgent<PointT>> &envAgent,
                        SentPointsContainer &pointsContainer,
                        const MPI_Comm &comm = MPI_COMM_WORLD):
            pointsContainer(pointsContainer)
    #else // MADVORO_WITH_MPI
        explicit SmallRangeAgent(const RangeFinder<PointT> *rangeFinder)
    #endif // MADVORO_WITH_MPI
    {
        #ifdef MADVORO_WITH_MPI
            this->ansAgent = new SmallRangeAnswerAgent(rangeFinder, pointsContainer, comm);
            this->talkAgent = new SmallRangeTalkAgent(envAgent, comm);
            // all of a batch's queries are known at its start: sent together, answered together
            this->queryAgent = new ThreePhasesQueryAgent<SmallRangeQueryData<PointT>, PointT>(this->talkAgent, this->ansAgent, false /* dont send messages to self */, comm);
        #else // MADVORO_WITH_MPI
            this->ansAgent = new SmallRangeAnswerAgent(rangeFinder);
        #endif // MADVORO_WITH_MPI
    }

    ~SmallRangeAgent()
    {
        #ifdef MADVORO_WITH_MPI
            delete this->queryAgent;
            delete this->talkAgent;
        #endif // MADVORO_WITH_MPI
        delete this->ansAgent;
    }

    inline std::vector<std::vector<size_t>> selfBatchAnswer(
        const std::vector<SmallRangeQueryData<PointT>> &smallQueriesBatch,
        std::array<std::unordered_set<size_t>, NUM_IMAGE_CODES> &ignoreSets)
    {
        return this->ansAgent->selfBatchAnswer(smallQueriesBatch, ignoreSets);
    }

    inline std::vector<std::vector<size_t>> selfBatchAnswerBitset(
        const std::vector<SmallRangeQueryData<PointT>> &smallQueriesBatch,
        std::array<MadVoro::DensePointBitset, NUM_IMAGE_CODES> &ignoreBitsets,
        size_t pointCount)
    {
        return this->ansAgent->selfBatchAnswerBitset(smallQueriesBatch, ignoreBitsets, pointCount);
    }

    #ifdef MADVORO_WITH_MPI
        inline QueryBatchInfo<SmallRangeQueryData<PointT>, PointT> runBatch(const std::vector<SmallRangeQueryData<PointT>> &queries)
        {
            return this->queryAgent->runBatch(queries);
        };

        // (see QueryAgent::setParallelFor)
        inline void setParallelFor(typename QueryAgent<SmallRangeQueryData<PointT>, PointT>::ParallelFor loop)
        {
            this->queryAgent->setParallelFor(std::move(loop));
        }
    #endif // MADVORO_WITH_MPI

    #ifdef MADVORO_WITH_MPI
        inline std::vector<std::vector<std::size_t>> &getSentPoints(){return this->pointsContainer.getSentData();};
        inline std::vector<std::vector<std::size_t>> &getRecvPoints(){return this->queryAgent->getRecvData();};
        inline const std::vector<std::vector<std::size_t>> &getRecvPoints() const{return this->queryAgent->getRecvData();};
        inline std::vector<int> &getSentProc(){return this->pointsContainer.getSentProc();};
        inline std::vector<int> &getRecvProc(){return this->queryAgent->getRecvProc();};

        // Diagnostics only: per-batch record written by runBatch while non-null (see mpi_utils/BatchTrace.hpp).
        inline void SetBatchTrace(QueryBatchTrace *Trace)
        {
            this->BatchTrace = Trace;
            this->queryAgent->SetBatchTrace(Trace);
        };
        inline const QueryBatchTrace *GetBatchTrace() const{return this->BatchTrace;};
    #endif // MADVORO_WITH_MPI

private:
    SmallRangeAnswerAgent *ansAgent;
    #ifdef MADVORO_WITH_MPI
        QueryAgent<SmallRangeQueryData<PointT>, PointT> *queryAgent;
        SmallRangeTalkAgent *talkAgent;
        SentPointsContainer &pointsContainer;
        QueryBatchTrace *BatchTrace = nullptr;
    #endif // MADVORO_WITH_MPI
};

#endif // SMALL_RANGE_AGENT_HPP
