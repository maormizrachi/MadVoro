#ifndef MADVORO_TETRAHEDRON_HPP
#define MADVORO_TETRAHEDRON_HPP

#include <cstddef>

class Tetrahedron
{
public:
    std::size_t points[4];
    std::size_t neighbors[4];
    bool checkBig;
    bool newTetra;
    bool isEmpty;

    Tetrahedron() : points(), neighbors(), checkBig(true), newTetra(true), isEmpty(false) {}

    Tetrahedron(const Tetrahedron &other) = default;
    Tetrahedron &operator=(const Tetrahedron &other) = default;
    ~Tetrahedron() = default;
};

static_assert(sizeof(Tetrahedron) == 8 * sizeof(std::size_t) + alignof(std::size_t),
              "Tetrahedron::isEmpty must fit inside existing tail padding");

#endif // MADVORO_TETRAHEDRON_HPP
