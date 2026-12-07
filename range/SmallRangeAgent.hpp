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
#include "ClosestRanksMode.hpp"
#include "FlatOctTreeFinder.hpp"
#include <sstream>
#include <string>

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
            bytes += serializer->insert(this->maxPointsToGet);
            return bytes;
        }

        force_inline size_t load(const Serializer *serializer, std::size_t byteOffset) override
        {
            size_t bytes = 0;
            bytes += serializer->extract(this->pointIdx, byteOffset);
            bytes += serializer->extract(this->center, byteOffset + bytes);
            bytes += serializer->extract(this->radius, byteOffset + bytes);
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
            SmallRangeAnswerAgent(const RangeFinder<PointT> *rangeFinder, SentPointsContainer &pointsContainer,
                                  const MPI_Comm &comm = MPI_COMM_WORLD,
                                  const MadVoro::FlatOctTreeFinder<PointT> *flatFinder = nullptr, int flatMode = 0):
                rangeFinder(rangeFinder), pointsContainer(pointsContainer),
                flatFinder_(flatFinder), flatMode_(flatMode)
            { (void)comm; }
        #else // MADVORO_WITH_MPI
            SmallRangeAnswerAgent(const RangeFinder<PointT> *rangeFinder,
                                  const MadVoro::FlatOctTreeFinder<PointT> *flatFinder = nullptr, int flatMode = 0):
                rangeFinder(rangeFinder), flatFinder_(flatFinder), flatMode_(flatMode)
            {}
        #endif // MADVORO_WITH_MPI

        inline size_t GetVerifyMismatches() const { return this->verifyMismatches_; }
        inline const std::string &GetVerifyFirstMismatch() const { return this->verifyFirstMismatch_; }

        std::vector<size_t> selfAnswer(const SmallRangeQueryData<PointT> &query, std::unordered_set<size_t> &ignore)
        {
            std::vector<size_t> indicesResult = this->rangeFinder->range(PointT(query.center.x, query.center.y, query.center.z), query.radius, query.maxPointsToGet, ignore);
            ignore.insert(indicesResult.begin(), indicesResult.end());
            return indicesResult;
        }

        void selfAnswerBitset(const SmallRangeQueryData<PointT> &query, MadVoro::DensePointBitset &ignore,
                              std::vector<size_t> &out)
        {
            this->flatFinder_->RangeWithBitset(
                PointT(query.center.x, query.center.y, query.center.z),
                query.radius, query.maxPointsToGet, &ignore, out);
            for(const size_t idx : out)
            {
                ignore.Set(idx);
            }
        }

        void selfAnswerVerified(const SmallRangeQueryData<PointT> &query,
                                std::unordered_set<size_t> &refIgnore,
                                MadVoro::DensePointBitset &fastIgnore,
                                std::vector<size_t> &out)
        {
            const PointT center(query.center.x, query.center.y, query.center.z);
            this->flatFinder_->RangeWithBitset(
                center, query.radius, query.maxPointsToGet, &fastIgnore, this->queryIndicesScratch_);
            out = this->rangeFinder->range(center, query.radius, query.maxPointsToGet, refIgnore);
            if(this->queryIndicesScratch_ != out)
            {
                this->RecordVerifyMismatch("small self answer", -1, query.pointIdx,
                                           this->queryIndicesScratch_.size(), out.size());
            }
            for(const size_t idx : out)
            {
                refIgnore.insert(idx);
                fastIgnore.Set(idx);
            }
        }

        #ifdef MADVORO_WITH_MPI
            std::vector<PointT> answer(const SmallRangeQueryData<PointT> &query, int _rank) override
            {
                const PointT center(query.center.x, query.center.y, query.center.z);
                if(this->flatMode_ == 1 && this->flatFinder_ != nullptr)
                {
                    const MadVoro::DensePointBitset *ignore = this->pointsContainer.getSentBitsetRank(_rank);
                    this->flatFinder_->RangeWithBitset(
                        center, query.radius, query.maxPointsToGet, ignore, this->queryIndicesScratch_);
                    this->pointsContainer.addPointsAsSentBitset(
                        _rank, this->queryIndicesScratch_, this->addedIndicesScratch_);
                    std::vector<PointT> result;
                    result.reserve(this->addedIndicesScratch_.size());
                    for(const size_t pointIdx : this->addedIndicesScratch_)
                    {
                        result.push_back(this->flatFinder_->getPoint(pointIdx));
                    }
                    return result;
                }
                if(this->flatMode_ == 2 && this->flatFinder_ != nullptr)
                {
                    const MadVoro::DensePointBitset *bitsetIgnore = this->pointsContainer.getSentBitsetRank(_rank);
                    this->flatFinder_->RangeWithBitset(
                        center, query.radius, query.maxPointsToGet, bitsetIgnore, this->queryIndicesScratch_);
                    const SentPointsContainer::PointsSet &hashIgnore =
                        this->pointsContainer.getSentDataSetRank(_rank);
                    std::vector<size_t> refIndices =
                        this->rangeFinder->range(center, query.radius, query.maxPointsToGet, hashIgnore);
                    if(this->queryIndicesScratch_ != refIndices)
                    {
                        this->RecordVerifyMismatch("small remote answer", _rank, query.pointIdx,
                                                   this->queryIndicesScratch_.size(), refIndices.size());
                    }
                    bool bitsetMismatch = false;
                    this->pointsContainer.addPointsAsSentVerified(
                        _rank, refIndices, this->addedIndicesScratch_, bitsetMismatch);
                    if(bitsetMismatch)
                    {
                        this->RecordVerifyMismatch("small remote sent-bitset", _rank, query.pointIdx,
                                                   this->queryIndicesScratch_.size(), refIndices.size());
                    }
                    std::vector<PointT> result;
                    result.reserve(this->addedIndicesScratch_.size());
                    for(const size_t pointIdx : this->addedIndicesScratch_)
                    {
                        result.push_back(this->rangeFinder->getPoint(pointIdx));
                    }
                    return result;
                }

                std::vector<PointT> result;
                std::vector<size_t> indicesResult;

                const SentPointsContainer::PointsSet &ignore = this->pointsContainer.getSentDataSetRank(_rank);

                indicesResult = this->rangeFinder->range(center, query.radius, query.maxPointsToGet, ignore);
                indicesResult = this->pointsContainer.addPointsAsSent(_rank, indicesResult);

                result.reserve(indicesResult.size());
                for(const size_t &pointIdx : indicesResult)
                {
                    result.push_back(this->rangeFinder->getPoint(pointIdx));
                }
                return result;
            }
        #endif // MADVORO_WITH_MPI

    private:
        void RecordVerifyMismatch(const char *kind, int rank, size_t pointIdx,
                                  size_t fastCount, size_t refCount)
        {
            if(this->verifyMismatches_ == 0)
            {
                std::ostringstream text;
                text << kind << " rank=" << rank << " point=" << pointIdx
                     << " fast_count=" << fastCount << " ref_count=" << refCount;
                this->verifyFirstMismatch_ = text.str();
            }
            ++this->verifyMismatches_;
        }

        const RangeFinder<PointT> *rangeFinder;
        #ifdef MADVORO_WITH_MPI
            SentPointsContainer &pointsContainer;
        #endif // MADVORO_WITH_MPI
        const MadVoro::FlatOctTreeFinder<PointT> *flatFinder_ = nullptr;
        int flatMode_ = 0;
        std::vector<size_t> queryIndicesScratch_;
        std::vector<size_t> addedIndicesScratch_;
        size_t verifyMismatches_ = 0;
        std::string verifyFirstMismatch_;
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
                        SentPointsContainer &pointsContainer, const MPI_Comm &comm = MPI_COMM_WORLD,
                        const MadVoro::FlatOctTreeFinder<PointT> *flatFinder = nullptr,
                        int flatLocalTreeMode = 0):
            pointsContainer(pointsContainer)
    #else // MADVORO_WITH_MPI
        SmallRangeAgent(const RangeFinder<PointT> *rangeFinder,
                        const MadVoro::FlatOctTreeFinder<PointT> *flatFinder = nullptr, int flatLocalTreeMode = 0)
    #endif // MADVORO_WITH_MPI
    {
        #ifdef MADVORO_WITH_MPI
            this->ansAgent = new SmallRangeAnswerAgent(
                rangeFinder, pointsContainer, comm, flatFinder, flatLocalTreeMode);
            this->talkAgent = new SmallRangeTalkAgent(envAgent, comm);
            this->queryAgent = new BuffersManagerQueryAgent<SmallRangeQueryData<PointT>, PointT>(this->talkAgent, this->ansAgent, false /* dont send messages to self */, comm);
            this->queryAgent->SetFlatRoutingMode(MadVoro::GetFlatRoutingMode());
            // this->queryAgent = new BusyWaitQueryAgent<SmallRangeQueryData<PointT>, PointT>(this->talkAgent, this->ansAgent, false /* dont send messages to self */, comm);
        #else // MADVORO_WITH_MPI
            this->ansAgent = new SmallRangeAnswerAgent(rangeFinder, flatFinder, flatLocalTreeMode);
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

    std::vector<std::vector<size_t>> selfBatchAnswer(const std::vector<SmallRangeQueryData<PointT>> &smallQueriesBatch, _set<size_t> &ignore)
    {
        std::vector<std::vector<size_t>> result;
        for(const SmallRangeQueryData<PointT> &query : smallQueriesBatch)
        {
            result.emplace_back(this->ansAgent->selfAnswer(query, ignore));
        }
        return result;
    }

    inline void selfAnswerBitset(const SmallRangeQueryData<PointT> &query,
                                 MadVoro::DensePointBitset &ignore,
                                 std::vector<size_t> &out)
    {
        this->ansAgent->selfAnswerBitset(query, ignore, out);
    }

    inline void selfAnswerVerified(const SmallRangeQueryData<PointT> &query,
                                   _set<size_t> &refIgnore,
                                   MadVoro::DensePointBitset &fastIgnore,
                                   std::vector<size_t> &out)
    {
        this->ansAgent->selfAnswerVerified(query, refIgnore, fastIgnore, out);
    }

    inline size_t GetFlatTreeVerifyMismatches() const
    {
        return this->ansAgent->GetVerifyMismatches();
    }

    inline const std::string &GetFlatTreeVerifyFirstMismatch() const
    {
        return this->ansAgent->GetVerifyFirstMismatch();
    }

    #ifdef MADVORO_WITH_MPI
        inline QueryBatchInfo<SmallRangeQueryData<PointT>, PointT> runBatch(const std::vector<SmallRangeQueryData<PointT>> &queries)
        {
            return this->queryAgent->runBatch(queries);
        };
    #endif // MADVORO_WITH_MPI

    #ifdef MADVORO_WITH_MPI
        inline std::vector<std::vector<std::size_t>> &getSentPoints(){return this->pointsContainer.getSentData();};
        inline std::vector<std::vector<std::size_t>> &getRecvPoints(){return this->queryAgent->getRecvData();};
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
