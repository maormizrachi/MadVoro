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
            SmallRangeAnswerAgent(SentPointsContainer &pointsContainer,
                                  const MadVoro::FlatOctTreeFinder<PointT> *flatFinder,
                                  const MPI_Comm &comm = MPI_COMM_WORLD):
                pointsContainer(pointsContainer), flatFinder_(flatFinder)
            { (void)comm; }
        #else // MADVORO_WITH_MPI
            explicit SmallRangeAnswerAgent(const MadVoro::FlatOctTreeFinder<PointT> *flatFinder):
                flatFinder_(flatFinder)
            {}
        #endif // MADVORO_WITH_MPI

        void selfAnswerBitset(const SmallRangeQueryData<PointT> &query,
                              std::array<MadVoro::DensePointBitset, NUM_IMAGE_CODES> &ignoreBitsets,
                              size_t pointCount,
                              std::vector<size_t> &out)
        {
            const int code = ImageCode(query.imageTranslation);
            MadVoro::DensePointBitset &ignore = ignoreBitsets[code];
            const MadVoro::DensePointBitset *ignorePtr = (ignore.Size() == 0) ? nullptr : &ignore;
            this->flatFinder_->RangeWithBitset(
                PointT(query.center.x, query.center.y, query.center.z),
                query.radius, query.maxPointsToGet, ignorePtr, out);
            if(!out.empty())
            {
                if(ignore.Size() == 0)
                {
                    ignore.Reset(pointCount);
                }
                for(const size_t idx : out)
                {
                    ignore.Set(idx);
                }
            }
        }

        #ifdef MADVORO_WITH_MPI
            std::vector<PointT> answer(const SmallRangeQueryData<PointT> &query, int _rank) override
            {
                const PointT center(query.center.x, query.center.y, query.center.z);
                const int code = ImageCode(query.imageTranslation);
                const MadVoro::DensePointBitset *ignore =
                    this->pointsContainer.getSentBitsetRank(_rank, code);
                this->flatFinder_->RangeWithBitset(
                    center, query.radius, query.maxPointsToGet, ignore, this->queryIndicesScratch_);
                this->pointsContainer.addPointsAsSentBitset(
                    _rank, this->queryIndicesScratch_, this->addedIndicesScratch_, code);
                std::vector<PointT> result;
                result.reserve(this->addedIndicesScratch_.size());
                for(const size_t pointIdx : this->addedIndicesScratch_)
                {
                    const PointT &pt = this->flatFinder_->getPoint(pointIdx);
                    result.push_back((code == ZERO_IMAGE_CODE) ? pt : (pt + query.imageTranslation));
                }
                return result;
            }
        #endif // MADVORO_WITH_MPI

    private:
        #ifdef MADVORO_WITH_MPI
            SentPointsContainer &pointsContainer;
        #endif // MADVORO_WITH_MPI
        const MadVoro::FlatOctTreeFinder<PointT> *flatFinder_ = nullptr;
        std::vector<size_t> queryIndicesScratch_;
        std::vector<size_t> addedIndicesScratch_;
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
        SmallRangeAgent(const std::shared_ptr<EnvironmentAgent<PointT>> &envAgent,
                        SentPointsContainer &pointsContainer,
                        const MadVoro::FlatOctTreeFinder<PointT> *flatFinder,
                        const MPI_Comm &comm = MPI_COMM_WORLD):
            pointsContainer(pointsContainer)
    #else // MADVORO_WITH_MPI
        explicit SmallRangeAgent(const MadVoro::FlatOctTreeFinder<PointT> *flatFinder)
    #endif // MADVORO_WITH_MPI
    {
        #ifdef MADVORO_WITH_MPI
            this->ansAgent = new SmallRangeAnswerAgent(pointsContainer, flatFinder, comm);
            this->talkAgent = new SmallRangeTalkAgent(envAgent, comm);
            this->queryAgent = new BuffersManagerQueryAgent<SmallRangeQueryData<PointT>, PointT>(this->talkAgent, this->ansAgent, false /* dont send messages to self */, comm);
        #else // MADVORO_WITH_MPI
            this->ansAgent = new SmallRangeAnswerAgent(flatFinder);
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

    inline void selfAnswerBitset(const SmallRangeQueryData<PointT> &query,
                                 std::array<MadVoro::DensePointBitset, NUM_IMAGE_CODES> &ignoreBitsets,
                                 size_t pointCount,
                                 std::vector<size_t> &out)
    {
        this->ansAgent->selfAnswerBitset(query, ignoreBitsets, pointCount, out);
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
