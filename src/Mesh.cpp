#include "Mesh.hpp"
#include <fstream>
#include <sstream>
#include <iostream>

bool Mesh::loadFromMsh(const std::string& filepath) {
    std::ifstream file(filepath);
    if (!file.is_open()) {
        std::cerr << "Error: Could not open mesh file: " << filepath << std::endl;
        return false;
    }

    std::string line;
    while (std::getline(file, line)) {
        if (line == "$Nodes") {
            int num_nodes;
            file >> num_nodes;
            nodes.resize(num_nodes);
            for (int i = 0; i < num_nodes; ++i) {
                int id;
                double x, y, z; // z is recorded but discarded for flat 2D domains
                file >> id >> x >> y >> z;
                nodes[id - 1] = {x, y}; // Map 1-based index parsing to 0-based memory
            }
        }
        else if (line == "$Elements") {
            int num_elements;
            file >> num_elements;
            for (int i = 0; i < num_elements; ++i) {
                int id, type, num_tags, reg_phys, reg_elem;
                file >> id >> type >> num_tags >> reg_phys >> reg_elem;
                
                if (type == 2) { // '2' is the universal identifier for structural T3 triangles
                    Element elem;
                    file >> elem.node_ids[0] >> elem.node_ids[1] >> elem.node_ids[2];
                    elem.node_ids[0]--;
                    elem.node_ids[1]--;
                    elem.node_ids[2]--;
                    elem.material_id = reg_phys;
                    elements.push_back(elem);
                } else {
                    std::string dummy;
                    std::getline(file, dummy); // Discard non-triangular bounds gracefully
                }
            }
        }
    }
    file.close();
    return true;
}

void Mesh::printSummary() const {
    std::cout << "\n===============================" << std::endl;
    std::cout << "      MESH PARSER MODULE       " << std::endl;
    std::cout << "===============================" << std::endl;
    std::cout << "Successfully Indexed Nodes:  " << nodes.size() << std::endl;
    std::cout << "Successfully Formed Elements: " << elements.size() << std::endl;
    std::cout << "===============================\n" << std::endl;
}