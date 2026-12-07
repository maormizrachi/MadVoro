#ifndef MADVORO_CLOSEST_RANKS_MODE_HPP
#define MADVORO_CLOSEST_RANKS_MODE_HPP

#include <stdexcept>
#include <string>

namespace MadVoro
{
    // How the big-query talk agent evaluates closest/furthest distances to the ranks a query sphere intersects, on a
    // point's first large ghost round (MADVORO_CLOSEST_RANKS_RESTRICTED in RICH):
    //   0  dense: one scan of every routing leaf for all ranks per point (default);
    //   1  restricted: only the leaves of the ranks the query intersects, through a per-owner leaf index;
    //   2  verify: both, selecting with the dense values and counting bit differences; a difference on any rank
    //      makes every rank of the build throw ClosestRanksVerifyError at the end of the ghost loop.
    // Both paths evaluate each leaf with the same non-inlined routine, so modes 0 and 1 give identical talk lists.
    // Process-wide: the caller must set the same value on every rank before the first build that uses it.
    inline int &ClosestRanksRestrictedModeStorage()
    {
        static int Mode = 0;
        return Mode;
    }

    inline void SetClosestRanksRestrictedMode(int Mode)
    {
        if(Mode < 0 || Mode > 2)
        {
            throw std::invalid_argument("MadVoro::SetClosestRanksRestrictedMode: mode must be 0, 1 or 2");
        }
        ClosestRanksRestrictedModeStorage() = Mode;
    }

    inline int GetClosestRanksRestrictedMode()
    {
        return ClosestRanksRestrictedModeStorage();
    }

    // Wave 2B exact partial-mesh optimization modes (0=reference default, 1=fast exact, 2=verify bit-for-bit).
    // All four are process-wide with ZERO MPI calls here; callers (e.g. HDSim3D) agree values across ranks first.
    inline int &FlatLocalTreeModeStorage()
    {
        static int Mode = 0;
        return Mode;
    }

    inline void SetFlatLocalTreeMode(int Mode)
    {
        if(Mode < 0 || Mode > 2)
        {
            throw std::invalid_argument("MadVoro::SetFlatLocalTreeMode: mode must be 0, 1 or 2");
        }
        FlatLocalTreeModeStorage() = Mode;
    }

    inline int GetFlatLocalTreeMode()
    {
        return FlatLocalTreeModeStorage();
    }

    inline int &FlatRoutingModeStorage()
    {
        static int Mode = 0;
        return Mode;
    }

    inline void SetFlatRoutingMode(int Mode)
    {
        if(Mode < 0 || Mode > 2)
        {
            throw std::invalid_argument("MadVoro::SetFlatRoutingMode: mode must be 0, 1 or 2");
        }
        FlatRoutingModeStorage() = Mode;
    }

    inline int GetFlatRoutingMode()
    {
        return FlatRoutingModeStorage();
    }

    inline int &DelaunayFastModeStorage()
    {
        static int Mode = 0;
        return Mode;
    }

    inline void SetDelaunayFastMode(int Mode)
    {
        if(Mode < 0 || Mode > 2)
        {
            throw std::invalid_argument("MadVoro::SetDelaunayFastMode: mode must be 0, 1 or 2");
        }
        DelaunayFastModeStorage() = Mode;
    }

    inline int GetDelaunayFastMode()
    {
        return DelaunayFastModeStorage();
    }

    inline int &VoronoiFastModeStorage()
    {
        static int Mode = 0;
        return Mode;
    }

    inline void SetVoronoiFastMode(int Mode)
    {
        if(Mode < 0 || Mode > 2)
        {
            throw std::invalid_argument("MadVoro::SetVoronoiFastMode: mode must be 0, 1 or 2");
        }
        VoronoiFastModeStorage() = Mode;
    }

    inline int GetVoronoiFastMode()
    {
        return VoronoiFastModeStorage();
    }

    namespace Exception
    {
        inline constexpr char const *VerifyMismatchPrefix = "MADVORO_VERIFY_MISMATCH:";

        inline std::string FormatVerifyMismatchMessage(const std::string &Message)
        {
            const std::string Prefix(VerifyMismatchPrefix);
            if(Message.compare(0, Prefix.size(), Prefix) == 0)
            {
                return Message;
            }
            return Prefix + " " + Message;
        }

        // Base exception for all MadVoro Mode-2 exactness verification failures. Not a MadVoroException,
        // so callers that fall back to a full mesh build on build errors rethrow it instead of masking it.
        class MadVoroVerifyError : public std::runtime_error
        {
        public:
            explicit MadVoroVerifyError(const std::string &Message) :
                std::runtime_error(FormatVerifyMismatchMessage(Message))
            {}
        };

        // Thrown together by every rank of a build when mode 2 found restricted and dense distances that differ. It
        // is not a MadVoroException, so callers that turn build failures into a full-build fallback can let it pass.
        class ClosestRanksVerifyError : public MadVoroVerifyError
        {
        public:
            explicit ClosestRanksVerifyError(const std::string &Message) : MadVoroVerifyError(Message) {}
        };
    }
}

#endif // MADVORO_CLOSEST_RANKS_MODE_HPP
