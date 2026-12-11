#pragma once
#include "model/config.hpp"
#include <array>
#include <vector>

namespace thermal {
using Field = std::vector<double>;
struct HeatRates {
    std::array<double, 4> boundary{};
    double source = 0;
    double total() const;
};
struct FaceConnection {
    std::size_t from;
    std::size_t to;
    double conductance;
};
struct OuterConnection {
    std::size_t cell;
    double area;
    double half_resistance;
};
// One grid face belonging to a position-resolved contact segment. half_a and
// half_b are the areal half control-volume resistances on the two sides.
struct ContactFace {
    std::size_t link;
    std::size_t range;
    double area;
    double half_a;
    double half_b;
};
struct BoundaryOperator {
    std::vector<double> diagonal;
    std::vector<double> forcing;
    std::array<std::vector<double>, 4> entering;
    std::array<double, 4> reservoir{};
    double source = 0;
    double stable_step = 0;
    // Effective conductance for every HeatOperator link for one constant
    // contact-schedule segment; contact links carry the active window's rc or
    // zero for an evidence-missing window.
    std::vector<double> link_g;
};
class HeatOperator {
public:
    explicit HeatOperator(const Config& config);
    BoundaryOperator prepare(const Stage& stage,
        const std::vector<std::size_t>& window_of_range = {}) const;
    HeatRates evaluate(const BoundaryOperator& boundary, const Field& values, Field& slope,
        std::vector<double>* contact_rate = nullptr) const;
    double energy(const Field& values) const;
    double volume() const;
    const Field& initial() const;
    std::size_t contact_count() const { return config_.contacts.size(); }
    const std::vector<ContactFace>& contact_faces() const { return contact_faces_; }
private:
    const Config& config_;
    Field capacity_;
    Field initial_;
    Field internal_degree_;
    std::vector<FaceConnection> links_;
    std::array<std::vector<OuterConnection>, 4> exterior_;
    std::vector<ContactFace> contact_faces_;
    std::vector<int> contact_face_by_link_;
    std::vector<std::size_t> x_link_;
    std::vector<std::size_t> y_link_;
};
}
