#include "NonPlanarWave.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <optional>
#include <utility>

namespace Slic3r {

static constexpr double PI_     = 3.14159265358979323846;
static constexpr double STEP    = 0.6;    // mm, longest straight piece on a wave
static constexpr double EPS_Z   = 0.0006; // just over the rounding of the G-code
static constexpr double MARGIN  = 1.;     // mm around the bounding box: wipes may leave the object
static constexpr double IRONING = 0.06;   // mm the edge of the nozzle tip may press into the line it leaves behind
static constexpr double GAP     = 0.04;   // mm between the nozzle tip and the layer below in front of it

// to_chars / from_chars: a printf would write decimal commas under some locales.
static void append(std::string &out, char axis, double value, int decimals)
{
    char buf[32];
    auto end = std::to_chars(buf, buf + sizeof(buf), value, std::chars_format::fixed, decimals).ptr;
    out += ' ';
    out += axis;
    out.append(buf, end);
}

bool NonPlanarWave::Region::limit(double max_relief, double max_layer_height, double nozzle_diameter, double printable_height)
{
    const double ramp = 0.8 * top - start;
    if (count < 1 || ramp < 1.)
        return false;
    // Layers get thinner and thicker along the wave: down to half, up to 80 % of the nozzle.
    const double stretch = std::min(0.5, 0.8 * nozzle_diameter / max_layer_height - 1.);
    amplitude = std::min({ amplitude, max_relief / 2., stretch / (1.5 / ramp + count * std::abs(twist) / top), printable_height - top - 1. });
    return amplitude > 0.05;
}

double NonPlanarWave::Region::wave(double x, double y, double z) const
{
    const double t  = std::clamp((z - start) / (0.8 * top - start), 0., 1.);
    const double dx = x - (x0 + x1) / 2., dy = y - (y0 + y1) / 2.;
    // The same crests get closer together towards the centre, so they have to get lower too.
    const double a = std::min(amplitude, std::hypot(dx, dy) * max_gradient / count);
    return t * t * (3. - 2. * t) * a * std::cos(count * (std::atan2(dy, dx) - twist * z / top));
}

double NonPlanarWave::Region::lift(double x, double y, double z, double press) const
{
    if (z <= start)
        return 0.;
    // The nozzle is a disc, not a point: rest it on the highest place it covers. This never adds slope.
    const double centre = wave(x, y, z);
    double       rim    = centre;
    for (int i = 0; tip_radius > 0. && i < 12; ++ i)
        rim = std::max(rim, wave(x + tip_radius * std::cos(i * PI_ / 6.), y + tip_radius * std::sin(i * PI_ / 6.), z));
    return std::max(centre, rim - press);
}

const NonPlanarWave::Region *NonPlanarWave::region_at(double x, double y) const
{
    for (const Region &r : m_regions)
        if (x > r.x0 - MARGIN && x < r.x1 + MARGIN && y > r.y0 - MARGIN && y < r.y1 + MARGIN)
            return &r;
    return nullptr;
}

double NonPlanarWave::lift(double x, double y, double z) const
{
    const Region *r = this->region_at(x, y);
    return r ? r->lift(x, y, z, IRONING) : 0.;
}

double NonPlanarWave::top() const
{
    double z = 0.;
    for (const Region &r : m_regions)
        z = std::max(z, r.top + r.amplitude);
    return z;
}

std::string NonPlanarWave::finish()
{
    std::string out;
    if (m_real_z < top() + 1.)
        go_to_z(top() + 1., out);
    return out;
}

void NonPlanarWave::go_to_z(double z, std::string &out)
{
    if (std::abs(z - m_real_z) < EPS_Z)
        return;
    out += "G1";
    append(out, 'Z', z, 3);
    out += '\n';
    m_real_z = z;
}

std::string NonPlanarWave::process(const std::string &gcode)
{
    std::string out;
    out.reserve(gcode.size());
    for (size_t begin = 0; begin < gcode.size();) {
        const size_t eol = gcode.find('\n', begin);
        const size_t end = eol == std::string::npos ? gcode.size() : eol + 1;
        this->process_line(std::string_view(gcode).substr(begin, end - begin), out);
        begin = end;
    }
    return out;
}

void NonPlanarWave::process_line(std::string_view line, std::string &out)
{
    const std::string_view code = line.substr(0, line.find_first_of(";\r\n"));
    if (code.substr(0, 3) == "G90" || code.substr(0, 3) == "G91")
        m_relative = code[2] == '1';
    if (code.size() < 4 || code[0] != 'G' || code[1] < '0' || code[1] > '3' || code[2] != ' ') {
        out += line;
        return;
    }

    std::optional<double> X, Y, Z, E, F, I, J;
    for (size_t i = 3; i < code.size(); ++ i) {
        std::optional<double> *axis = nullptr;
        switch (code[i]) {
        case 'X': axis = &X; break;
        case 'Y': axis = &Y; break;
        case 'Z': axis = &Z; break;
        case 'E': axis = &E; break;
        case 'F': axis = &F; break;
        case 'I': axis = &I; break;
        case 'J': axis = &J; break;
        }
        double value;
        if (axis != nullptr && std::from_chars(code.data() + i + 1, code.data() + code.size(), value).ec == std::errc())
            *axis = value;
    }

    if (m_relative) {
        m_x += X.value_or(0.);
        m_y += Y.value_or(0.);
        m_z += Z.value_or(0.);
        m_real_z += Z.value_or(0.);
        out += line;
        return;
    }

    const bool   arc = code[1] > '1';
    const double x0 = m_x, y0 = m_y, z0 = m_z;
    const double x1 = X.value_or(x0), y1 = Y.value_or(y0), z1 = Z.value_or(z0);
    const auto   pass_through = [&]() { out += line; m_real_z = z1; };
    const auto   feedrate     = [&]() { if (F) { append(out, 'F', *F, 0); F.reset(); } };
    m_x = x1;
    m_y = y1;
    m_z = z1;

    if (! arc && x1 == x0 && y1 == y0) {
        if (Z) {
            m_on_line = false;
            const double z = z1 + this->lift(x1, y1, z1);
            if (std::abs(z - z1) < EPS_Z && std::abs(m_real_z - z0) < EPS_Z)
                return pass_through();
            // A hop that is asked for while already higher than that has nothing to do.
            const bool move = z1 <= z0 || z > m_real_z;
            if (move || E || F) {
                out += "G1";
                if (move) {
                    append(out, 'Z', z, 3);
                    m_real_z = z;
                }
                if (E)
                    append(out, 'E', *E, 5);
                feedrate();
                out += '\n';
            }
        } else {
            if (E && *E > 0. && ! m_on_line)
                this->go_to_z(z1 + this->lift(x1, y1, z1), out);
            out += line;
        }
        return;
    }

    // Point at a share s of the way, on the line or on the arc.
    double cx = 0., cy = 0., radius = 0., angle = 0., sweep = 0., length = std::hypot(x1 - x0, y1 - y0);
    if (arc) {
        cx     = x0 + I.value_or(0.);
        cy     = y0 + J.value_or(0.);
        radius = std::hypot(x0 - cx, y0 - cy);
        angle  = std::atan2(y0 - cy, x0 - cx);
        sweep  = std::atan2(y1 - cy, x1 - cx) - angle;
        if (code[1] == '2' && sweep >= -1e-9)
            sweep -= 2. * PI_;
        else if (code[1] == '3' && sweep <= 1e-9)
            sweep += 2. * PI_;
        length = std::abs(sweep) * radius;
    }
    const auto at = [&](double s, double &x, double &y) {
        if (arc && s < 1.) {
            x = cx + radius * std::cos(angle + s * sweep);
            y = cy + radius * std::sin(angle + s * sweep);
        } else {
            x = x0 + s * (x1 - x0);
            y = y0 + s * (y1 - y0);
        }
    };
    const int    n     = std::max(1, int(std::ceil(length / STEP)));
    const double above = std::max(z0, z1);
    double       highest = 0., x, y;
    bool         flat    = true;
    for (int i = 0; i <= n; ++ i) {
        at(double(i) / n, x, y);
        const double up = this->lift(x, y, above);
        highest = i == 0 ? up : std::max(highest, up);
        flat    = flat && std::abs(up) < 1e-6;
    }

    const bool continues = std::exchange(m_on_line, E.has_value());
    if (! E) {
        // Travel: up to the highest place on the way, then across. The way down waits for the next extrusion.
        if (flat && std::abs(m_real_z - z0) < EPS_Z)
            return pass_through();
        if (above + highest > m_real_z + EPS_Z) {
            out += "G1";
            append(out, 'Z', above + highest, 3);
            feedrate();
            out += '\n';
            m_real_z = above + highest;
        }
        out += "G1";
        append(out, 'X', x1, 3);
        append(out, 'Y', y1, 3);
        feedrate();
        out += '\n';
        return;
    }

    if (! continues)
        this->go_to_z(z0 + this->lift(x0, y0, z0), out);
    if (flat)
        return pass_through();
    for (int i = 1; i <= n; ++ i) {
        const double s = double(i) / n, z = z0 + s * (z1 - z0);
        double       px, py, stretch = 1., up = 0.;
        at(s - 1. / n, px, py);
        at(s, x, y);
        if (const Region *r = this->region_at(x, y)) {
            // The flow follows the height the layer really has at this place.
            const double mx = (px + x) / 2., my = (py + y) / 2.;
            stretch = 1. + (r->wave(mx, my, z + 0.01) - r->wave(mx, my, z - 0.01)) / 0.02;
            // Uphill there is only the layer below in front of the tip. Downhill the tip leaves the fresh line behind, higher up.
            const bool uphill = r->wave(x, y, z) > r->wave(px, py, z);
            up = r->lift(x, y, z, uphill ? std::max(IRONING, r->layer_height * stretch - GAP) : IRONING);
        }
        m_real_z = z + up;
        out += "G1";
        append(out, 'X', x, 3);
        append(out, 'Y', y, 3);
        append(out, 'Z', m_real_z, 3);
        append(out, 'E', *E / n * (*E > 0. ? stretch : 1.), 5);
        feedrate();
        out += '\n';
    }
}

} // namespace Slic3r
