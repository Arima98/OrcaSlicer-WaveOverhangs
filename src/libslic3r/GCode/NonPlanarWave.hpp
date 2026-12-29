#ifndef slic3r_NonPlanarWave_hpp_
#define slic3r_NonPlanarWave_hpp_

#include <string>
#include <string_view>
#include <vector>

namespace Slic3r {

// Bends the flat layers of an object into waves while the G-code is being written,
// so that the preview, the time estimate and the printer all get the same tool path.
class NonPlanarWave
{
public:
    // One printed copy of an object, in G-code coordinates (mm, radians).
    struct Region
    {
        double x0, y0, x1, y1;  // bounding box
        double amplitude;       // the surface goes this much up and down
        double max_gradient;    // tan() of the steepest slope the head clears
        int    count;           // crests per turn
        double twist;           // turn of the crests from the bottom to the top
        double start;           // everything below stays flat
        double top;             // height of the flat object
        double tip_radius;      // flat tip of the nozzle
        double layer_height;    // thinnest layer

        // Lowers the amplitude to what the head and the layer height allow. Returns false if nothing is left to bend.
        bool   limit(double max_relief, double max_layer_height, double nozzle_diameter, double printable_height);
        // Height of the plastic over the flat layer.
        double wave(double x, double y, double z) const;
        // Height of the nozzle over the flat layer, when its flat tip may press into the plastic this much.
        double lift(double x, double y, double z, double press) const;
    };

    explicit NonPlanarWave(std::vector<Region> regions) : m_regions(std::move(regions)) {}

    std::string process(const std::string &gcode);
    // Straight up above the highest crest: the end G-code only knows the height of the flat object.
    std::string finish();
    double      top() const;

private:
    void   process_line(std::string_view line, std::string &out);
    void   go_to_z(double z, std::string &out);
    double lift(double x, double y, double z) const;
    const Region *region_at(double x, double y) const;

    std::vector<Region> m_regions;
    // Position on the flat path, and the height where the nozzle really is.
    double              m_x = 0., m_y = 0., m_z = 0., m_real_z = 0.;
    bool                m_relative = false;
    bool                m_on_line = false; // the last move ended a printed line: the next one continues at its height
};

} // namespace Slic3r

#endif // slic3r_NonPlanarWave_hpp_
