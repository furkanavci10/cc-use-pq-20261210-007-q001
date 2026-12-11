#pragma once
#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <iosfwd>
#include <string>
#include <vector>

namespace thermal {
enum class Face : std::size_t { west, east, south, north };
enum class BoundaryKind { insulated, fixed, film };
// Evidence tier of a contact condition. A proven window carries a measured
// pressure-derived or inherited contact resistance; a missing window records
// only that the fixture was changed and credits no contact heat in the
// evidence-only trial.
enum class ContactKind { pressure, unchanged, missing };

struct Material {
    std::string name;
    double kx;
    double ky;
    double capacity;
};

struct Block {
    std::size_t x0, x1, y0, y1;
    std::size_t material;
    double initial;
};

struct Boundary {
    BoundaryKind kind = BoundaryKind::insulated;
    double ambient = 0;
    double transfer = 0;
};

struct Stage {
    std::string name;
    double end;
    std::array<Boundary, 4> sides;
    double generation;
};

struct Probe {
    std::string name;
    std::size_t x, y;
    double threshold;
    double limit;
};

// A position-resolved seam segment. vertical == true means the seam runs along
// the y direction at grid cut x = cut*dx, joining columns cut-1 and cut over
// rows along0..along1-1. vertical == false runs along x at y cut cut*dy,
// joining rows cut-1 and cut over columns along0..along1-1.
struct ContactRange {
    std::string name;
    bool vertical = true;
    std::size_t cut = 0;
    std::size_t along0 = 0;
    std::size_t along1 = 0;
};

// One effective time window of a contact range. rc is the areal contact
// resistance [m^2 K/W] in series with the two half control volumes and is
// meaningful only for pressure/unchanged evidence.
struct ContactWindow {
    std::size_t range = 0;
    double t0 = 0, t1 = 0;
    ContactKind kind = ContactKind::missing;
    double rc = 0;
    double pressure = 0;
    std::string basis;
};

// A named review scope: an independent specimen or a spatial zone inside a
// box. Rectangles are half-open cell index ranges.
struct Specimen {
    std::string name;
    std::size_t x0, x1, y0, y1;
};

struct Config {
    std::size_t nx = 0, ny = 0;
    double width = 0, height = 0, max_step = 0;
    std::size_t step_budget = 0;
    std::vector<Material> materials;
    std::vector<Block> blocks;
    std::vector<Stage> stages;
    std::vector<Probe> probes;
    std::vector<ContactRange> contacts;
    std::vector<ContactWindow> contact_windows;
    std::vector<Specimen> specimens;

    std::size_t cell(std::size_t x, std::size_t y) const;
    double dx() const;
    double dy() const;
    double start(std::size_t stage) const;
    double horizon() const;
};

constexpr std::size_t max_cells = 262144;
constexpr std::size_t max_stages = 128;
constexpr std::size_t max_probes = 64;
constexpr std::size_t max_contact_ranges = 64;
constexpr std::size_t max_contact_windows = 256;
constexpr std::size_t max_specimens = 32;
// Required absolute two-sided contact energy cancellation, J/m per unit
// thickness. Both side ledgers are accumulated from the same discrete flux
// with the stage heat weights, so residuals stay at rounding scale.
constexpr double contact_cancel_tolerance = 1e-8;

const char* name_of(Face face);
const char* contact_kind_name(ContactKind kind);
ContactKind contact_kind_from_name(const std::string& token);
void validate(const Config& config);
Config parse_config(std::istream& stream);
Config load_config(const std::filesystem::path& path);
std::string canonical_config(const Config& config);
std::uint64_t fingerprint(const std::string& text);
std::string hex_fingerprint(std::uint64_t value);
}
