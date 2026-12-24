#include "catch.hpp"
#include "../cppambergromacs/CppLibAmberGromacs.hpp"
#include <cstdio>
#include <cstring>
#include <fstream>

namespace nc_test {

struct BigEndian {
	string s;
	void u32(uint32_t v) { for(int k= 24; k >= 0; k-= 8) s+= char((v >> k) & 0xff); }
	void u64(uint64_t v) { u32(uint32_t(v >> 32)); u32(uint32_t(v)); }
	void f32(float v)    { uint32_t u; memcpy(&u, &v, 4); u32(u); }
	void f64(double v)   { uint64_t u; memcpy(&u, &v, 8); u64(u); }
	void name(const string& n) { u32(n.size()); s+= n; s.append((4 - n.size()%4) % 4, '\0'); }
};

// Minimal AMBER NetCDF trajectory (classic format, 64-bit offset). Frame k is shifted k Angstrom in x
static void writeTrajectory(const string& file, const vector<Vector>& xyz, const double len[3], const double ang[3], int nframes) {
	const uint32_t natom= xyz.size();
	auto header= [&](uint64_t start) {
		BigEndian h; h.s= string("CDF") + char(2); h.u32(nframes);
		h.u32(0x0A); h.u32(5);
		const std::pair<const char*, uint32_t> dims[]= {{"frame",0}, {"spatial",3}, {"atom",natom}, {"cell_spatial",3}, {"cell_angular",3}};
		for(const auto& d: dims) { h.name(d.first); h.u32(d.second); }
		h.u32(0x0C); h.u32(1); h.name("Conventions"); h.u32(2); h.name("AMBER"); // a global attribute (NC_CHAR)
		h.u32(0x0B); h.u32(3);
		auto var= [&](const string& n, const vector<uint32_t>& dimids, uint32_t type, uint32_t size, uint64_t begin) {
			h.name(n); h.u32(dimids.size()); for(uint32_t d: dimids) h.u32(d);
			h.u32(0); h.u32(0); // no attributes
			h.u32(type); h.u32(size); h.u64(begin);
		};
		var("coordinates",  {0,2,1}, 5, natom*12, start);
		var("cell_lengths", {0,3},   6, 24,       start + natom*12);
		var("cell_angles",  {0,4},   6, 24,       start + natom*12 + 24);
		return h.s;
	};
	BigEndian data;
	for(int k= 0; k < nframes; k++) {
		for(const Vector& p: xyz) { data.f32(p.x + k); data.f32(p.y); data.f32(p.z); }
		for(int i= 0; i < 3; i++) data.f64(len[i]);
		for(int i= 0; i < 3; i++) data.f64(ang[i]);
	}
	ofstream(file, ios::binary) << header(header(0).size()) << data.s;
}

}

TEST_CASE("AMBER NetCDF reader", "[NetCDF][Reader]") {
	TopolInfo topol= ReaderFactory::createTopologyReader(ReaderFactory::ProgramFormat::AMBER_NETCDF)->readTopology("../files/control_bulk_amber.prmtop");
	ConfigurationBulk pdb(ReaderFactory::createCoordinateReader(ReaderFactory::ProgramFormat::AMBER), "../files/control_bulk_amber.pdb", topol);
	vector<Vector> xyz;
	for(int m= 1; m <= pdb.getNMolec(); m++)
		for(int a= 1; a <= pdb.getMolec(m).getNAtoms(); a++) xyz.push_back(pdb.getMolec(m).getAtom(a).getPosition());
	const Vector L= pdb.getBounds();
	const double len[3]= {L.x, L.y, L.z}, ortho[3]= {90, 90, 90}, octa[3]= {109.471219, 109.471219, 109.471219};
	nc_test::writeTrajectory("test.nc", xyz, len, ortho, 3);
	CoordinateReader* reader= ReaderFactory::createCoordinateReader(ReaderFactory::ProgramFormat::AMBER_NETCDF);

	CHECK(AmberNetCDFCoordinateReader::countFrames("test.nc") == 3);
	for(int frame: {0, 2}) {
		reader->setFrame(frame);
		ConfigurationBulk conf(reader, "test.nc", topol);
		CHECK(conf.getNMolec() == pdb.getNMolec());
		CHECK(distanceWithoutPBC(conf.getBounds(), L) < 1e-4);
		for(int m: {1, 500, 10000}) {
			CHECK(conf.getMolec(m).isWater());
			for(int a= 1; a <= pdb.getMolec(m).getNAtoms(); a++)
				CHECK(distanceWithoutPBC(conf.getMolec(m).getAtom(a).getPosition(), pdb.getMolec(m).getAtom(a).getPosition() + Vector(frame,0,0)) < 1e-4);
		}
		for(int m= 1; m <= 20; m++) CHECK(conf.findNearby(m, 3.5) == pdb.findNearby(m, 3.5));
	}

	reader->setFrame(3);
	CHECK_THROWS_AS(ConfigurationBulk(reader, "test.nc", topol), std::runtime_error);
	reader->setFrame(0);

	nc_test::writeTrajectory("test.nc", xyz, len, octa, 1);
#ifdef USE_TRICLINIC_PBC
	ConfigurationBulk tri(reader, "test.nc", topol);
	CHECK_FALSE(tri.getBounds().isOrthorhombic());
#else
	CHECK_THROWS_AS(ConfigurationBulk(reader, "test.nc", topol), std::runtime_error);
#endif

	ofstream("test.nc", ios::binary) << "\x89HDF\r\n\x1a\n"; // NetCDF-4 is not supported
	CHECK_THROWS_AS(ConfigurationBulk(reader, "test.nc", topol), std::runtime_error);
	nc_test::writeTrajectory("test.nc", vector<Vector>(10), len, ortho, 1); // wrong number of atoms
	CHECK_THROWS_AS(ConfigurationBulk(reader, "test.nc", topol), std::runtime_error);
	CHECK_THROWS_AS(ConfigurationBulk(reader, "missing.nc", topol), std::runtime_error);
	std::remove("test.nc");
}
