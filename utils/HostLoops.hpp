// The build's host loops by phase, as callables for code that takes a parallel loop (search trees, the Hilbert order,
// the points manager, other ranks' searches): each is a VOLT::HostParallelFor of its phase's feature
#ifndef MADVORO_UTILS_HOST_LOOPS_HPP
#define MADVORO_UTILS_HOST_LOOPS_HPP

#include <cstddef>

#include "VOLT/Host.hpp"

namespace MadVoro
{
namespace build_loops
{
    //! \brief The points' order and search trees, and the points manager's exchanges
    inline constexpr auto Points = [](std::size_t n, const auto &task) { VOLT::HostParallelFor("madvoro.build.points", n, task); };

    //! \brief The ghost rounds' searches: in the rank's points, of other ranks' points added to their tree, and other ranks' searches answered
    inline constexpr auto Ghosts = [](std::size_t n, const auto &task) { VOLT::HostParallelFor("madvoro.build.ghosts", n, task); };
} // namespace build_loops
} // namespace MadVoro

#endif // MADVORO_UTILS_HOST_LOOPS_HPP
