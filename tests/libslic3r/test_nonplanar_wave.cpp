#include <catch2/catch_all.hpp>

#include "libslic3r/GCode/NonPlanarWave.hpp"

#include <cmath>
#include <cstdio>
#include <sstream>

using namespace Slic3r;

static NonPlanarWave::Region cup() { return { 80, 70, 120, 110, 1.5, std::tan(0.6), 4, 0.5, 1, 20, 0.52, 0.2 }; }

static std::string ring(double z)
{
    std::string out;
    char        buf[96];
    for (int i = 0; i <= 90; ++ i) {
        const double a = i * 2. * 3.14159265358979 / 90;
        std::snprintf(buf, sizeof(buf), "G1 X%.3f Y%.3f%s\n", 100 + 19 * std::cos(a), 90 + 19 * std::sin(a), i ? " E0.05" : "");
        out += buf;
        if (i == 0) {
            std::snprintf(buf, sizeof(buf), "G1 Z%.3f\nG1 E.8 F1800\n", z);
            out += buf;
        }
    }
    return out;
}

TEST_CASE("Nonplanar waves", "[NonPlanarWave]") {
    NonPlanarWave::Region region = cup();

    SECTION("The amplitude is limited by the head, the layers and the printer") {
        REQUIRE(region.limit(8., 0.2, 0.4, 200.));
        REQUIRE(region.amplitude == Catch::Approx(1.5));
        REQUIRE(region.limit(2., 0.2, 0.4, 200.));
        REQUIRE(region.amplitude == Catch::Approx(1.));
        REQUIRE(! cup().limit(8., 0.32, 0.4, 200.)); // no room for thicker layers
        REQUIRE(! cup().limit(8., 0.2, 0.4, 20.5));
        region     = cup();
        region.top = 2.;
        REQUIRE(! region.limit(8., 0.2, 0.4, 200.));
    }

    SECTION("Flat parts of the G-code are not touched") {
        NonPlanarWave     wave({ region });
        const std::string gcode = ";LAYER_CHANGE\nG1 Z.2 F900\nM204 S500\n" + ring(0.2) + "G1 E-.8 F2400\nG1 X10 Y10 F9000\nG1 Z20 F900\nG1 X20 E1\nG2 X30 I5 J0 E1 ; arc\n";
        REQUIRE(wave.process(gcode) == gcode);
    }

    SECTION("A bent ring: same plan, same plastic, gentle slopes") {
        NonPlanarWave wave({ region });
        wave.process("G1 X119 Y90 Z18\n");
        const std::string  bent = wave.process(ring(18.));
        std::istringstream in(bent);
        double x = 0, y = 0, z = 0, e = 0, low = 1e9, high = 0, nx, ny, nz, ne;
        for (std::string line; std::getline(in, line);) {
            if (std::sscanf(line.c_str(), "G1 X%lf Y%lf Z%lf E%lf", &nx, &ny, &nz, &ne) != 4)
                continue;
            REQUIRE(std::hypot(nx - 100, ny - 90) == Catch::Approx(19.).margin(0.03));
            if (e > 0.)
                REQUIRE(std::abs(nz - z) <= std::hypot(nx - x, ny - y) * std::tan(0.6) + 0.002);
            x = nx; y = ny; z = nz; e += ne;
            low  = std::min(low, nz);
            high = std::max(high, nz);
        }
        // One way down to the start, then the line never stops to correct its height.
        REQUIRE(bent.find("G1 Z") == bent.rfind("G1 Z"));
        REQUIRE(e == Catch::Approx(90 * 0.05).epsilon(0.02));
        REQUIRE(high == Catch::Approx(19.5).margin(0.01));
        REQUIRE(low < 16.7);
        // Travelling across goes over the crests, and the end lifts above all of them.
        wave.process("G1 E-.8\nG1 X81 Y90\n");
        REQUIRE(wave.finish() == "G1 Z22.500\n");
    }

    SECTION("Wipes and arcs follow the wave") {
        NonPlanarWave wave({ region });
        wave.process("G1 X119 Y90 Z18\n");
        const std::string arc = wave.process("G3 X100 Y109 I-19 J0 E1 F1200\n");
        REQUIRE(std::count(arc.begin(), arc.end(), '\n') > 45);
        REQUIRE(arc.find("G3") == std::string::npos);
        REQUIRE(arc.find("F1200") == arc.rfind("F1200"));
        REQUIRE(wave.process("G1 X99 Y109 E-.2\n").find("Z") != std::string::npos);
    }
}
