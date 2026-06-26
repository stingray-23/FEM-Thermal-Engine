#ifndef MESH_HPP
#define MESH_HPP

#include <vector>
#include <string>
#include <array>

// Holds spatial coordinates in 2D space
struct Node {
    double x;
    double y;
};

// Represents a single 3-node linear triangular element (T3)
struct Element {
    std::array<int, 3> node_ids; // Maps to global 0-based index locations
    int material_id;             // Keeps track of unique spatial material profiles
};

// Geometry management system
class Mesh {
public:
    std::vector<Node> nodes;
    std::vector<Element> elements;
    std::vector<int> dirichlet_nodes; // Tracks where temperatures are fixed on borders

    Mesh() = default;

    // Direct mesh parser interface
    bool loadFromMsh(const std::string& filepath);
    void printSummary() const;
};

#endif // MESH_HPP