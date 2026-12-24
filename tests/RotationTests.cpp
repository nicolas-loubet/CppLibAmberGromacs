#include "catch.hpp"
#include "../cppambergromacs/CppLibAmberGromacs.hpp"
#include <cstdio>
#include <fstream>
#include <random>
#include <set>

namespace rot_test {

static const Vector AXIS(1, 2, 3);
static const Real ANGLE= 0.7;
static Vector turn(const Vector& v) { return v.rotatedAround(AXIS, ANGLE); }

// Writes a copy of a PDB: translated, each molecule re-imaged by its first atom (molecules stay whole) and then rotated.
// With reimage_after, the order is wrong (rotate, then re-image with the unrotated box): that corrupts the system.
static string writeRotated(const string& pdb, const Configuration& ref, const string& out, Real noise= 0, bool reimage_after= false, bool make_whole= false) {
	ifstream in(pdb); ofstream of(out);
	const Vector L= ref.getBounds();
	std::mt19937 gen(5); std::uniform_real_distribution<float> u(-1, 1);
	int mol= 1, atom= 0; Vector shift, first;
	string line;
	while(getline(in, line)) {
		if(line.rfind("ATOM", 0) == 0 || line.rfind("HETATM", 0) == 0) {
			Vector p(std::stof(line.substr(30,8)), std::stof(line.substr(38,8)), std::stof(line.substr(46,8)));
			p= p + Vector(5, -7, 11);
			if(reimage_after) p= turn(p);
			if(atom == 0) shift= Vector(L.x*std::floor(p.x/L.x), L.y*std::floor(p.y/L.y), L.z*std::floor(p.z/L.z));
			p= p - shift;
			if(atom == 0) first= p;
			else if(make_whole) p= p - Vector(L.x*std::round((p.x-first.x)/L.x), L.y*std::round((p.y-first.y)/L.y), L.z*std::round((p.z-first.z)/L.z));
			if(!reimage_after) p= turn(p);
			p= p + Vector(u(gen), u(gen), u(gen))*noise;
			char buf[25]; snprintf(buf, sizeof(buf), "%8.3f%8.3f%8.3f", p.x, p.y, p.z);
			line.replace(30, 24, buf);
			if(++atom == ref.getMolec(mol).getNAtoms()) { atom= 0; mol++; }
		}
		of << line << '\n';
	}
	return out;
}

// Same neighbours, except for pairs sitting on the cutoff (PDB rounding)
static void checkNeighbours(const Configuration& ref, const vector<int>& a, const vector<int>& b, int center, Real cut) {
	std::set<int> A(a.begin(), a.end()), B(b.begin(), b.end());
	for(int id= 1; id <= ref.getNMolec(); id++)
		if(A.count(id) != B.count(id))
			CHECK(ref.getMolec(center).distanceTo(ref.getMolec(id), ref.getBounds()) == Approx(cut).margin(5e-3));
}

}

TEST_CASE("Rotated box: PBC functions", "[Rotation][PBC]") {
	PBCBox box(Vector(10, 13, 8));
#ifdef USE_TRICLINIC_PBC
	const PBCBox shapes[]= {box, PBCBox::fromAngles(10, 10, 10, 109.471219, 109.471219, 109.471219)};
#else
	const PBCBox shapes[]= {box};
#endif
	std::mt19937 gen(1); std::uniform_real_distribution<float> u(-20, 20);
	for(const PBCBox& ref: shapes) {
		PBCBox rotated= ref;
		const Vector c0= rot_test::turn(Vector(1,0,0)), c1= rot_test::turn(Vector(0,1,0)), c2= rot_test::turn(Vector(0,0,1));
		rotated.rot= Rotation(c0, c1, c2);
		for(int i= 0; i < 200; i++) {
			const Vector a(u(gen), u(gen), u(gen)), b(u(gen), u(gen), u(gen));
			const Vector ra= rot_test::turn(a), rb= rot_test::turn(b);
			REQUIRE(distancePBC(ra, rb, rotated) == Approx(distancePBC(a, b, ref)).margin(1e-3));
			REQUIRE(distanceWithoutPBC(displacementPBC(ra, rb, rotated), rot_test::turn(displacementPBC(a, b, ref))) < 1e-3);
		}
	}
}

TEST_CASE("Rotated configuration: bulk water", "[Rotation][Configuration]") {
	TopolInfo topol= ReaderFactory::createTopologyReader(ReaderFactory::ProgramFormat::AMBER)->readTopology("../files/control_bulk_amber.prmtop");
	CoordinateReader* reader= ReaderFactory::createCoordinateReader(ReaderFactory::ProgramFormat::AMBER);
	const string pdb= "../files/control_bulk_amber.pdb";
	ConfigurationBulk ref(reader, pdb, topol);
	const string file= rot_test::writeRotated(pdb, ref, "rotated_bulk.pdb");
	ConfigurationBulk conf(reader, file, topol);

	const Vector before= conf.getMolec(1).getAtom(2).getPosition();
	conf.setRotationFrom(ref);
	CHECK(conf.getBounds().rot.active);
	CHECK(conf.getMolec(1).getAtom(2).getPosition() == before); // coordinates are not modified
	const Vector z= conf.getBounds().rot.toLabFrame(Vector(0,0,1));
	CHECK(distanceWithoutPBC(z, rot_test::turn(Vector(0,0,1))) < 1e-4);

	for(int id= 1; id <= 200; id++) {
		rot_test::checkNeighbours(ref, ref.findNearby(id, 3.5), conf.findNearby(id, 3.5), id, 3.5);
		CHECK(conf.v_4S(id) == Approx(ref.v_4S(id)).margin(0.2));
		CHECK(conf.vI(id) == Approx(ref.vI(id)).margin(0.2));
	}
	ConfigurationBulk copy(conf);
	CHECK(copy.getBounds().rot.active);

	// a rotated configuration also works as the reference
	ConfigurationBulk conf2(reader, file, topol);
	conf2.setRotationFrom(conf);
	CHECK(distanceWithoutPBC(conf2.getBounds().rot.toLabFrame(Vector(0,0,1)), z) < 1e-4);

	// the reference has molecules split by the boundary and the rotated file has them whole
	ConfigurationBulk whole(reader, rot_test::writeRotated(pdb, ref, "noisy_bulk.pdb", 0, false, true), topol);
	whole.setRotationFrom(ref);
	CHECK(distanceWithoutPBC(whole.getBounds().rot.toLabFrame(Vector(0,0,1)), z) < 1e-4);

	// the same file is not rotated
	ConfigurationBulk same(reader, pdb, topol);
	same.setRotationFrom(ref);
	CHECK_FALSE(same.getBounds().rot.active);

	// coordinates that are not a rigid rotation of the reference are rejected
	ConfigurationBulk noisy(reader, rot_test::writeRotated(pdb, ref, "noisy_bulk.pdb", 0.1), topol);
	CHECK_THROWS_AS(noisy.setRotationFrom(ref), std::runtime_error);
	CHECK_FALSE(noisy.getBounds().rot.active);
	CHECK_THROWS_AS(conf.setRotationFrom(Configuration()), std::runtime_error);

	// re-imaged after rotating: each molecule is fine, but their relative positions are not
	ConfigurationBulk broken(reader, rot_test::writeRotated(pdb, ref, "noisy_bulk.pdb", 0, true), topol);
	CHECK_THROWS_AS(broken.setRotationFrom(ref), std::runtime_error);
	std::remove("rotated_bulk.pdb"); std::remove("noisy_bulk.pdb");
}

TEST_CASE("Rotated configuration: lipid order parameter", "[Rotation][Configuration]") {
	TopolInfo topol= ReaderFactory::createTopologyReader(ReaderFactory::ProgramFormat::AMBER)->readTopology("../files/amber.prmtop");
	CoordinateReader* reader= ReaderFactory::createCoordinateReader(ReaderFactory::ProgramFormat::AMBER);
	const string pdb= "../files/amber_frame_1.pdb";
	ConfigurationLipid ref(reader, pdb, topol);
	ConfigurationLipid conf(reader, rot_test::writeRotated(pdb, ref, "rotated_lipid.pdb"), topol);
	conf.setRotationFrom(ref);

	int lipids= 0;
	for(int id= 1; id <= ref.getNMolec() && lipids < 5; id++) {
		if(ref.getMolec(id).getNAtoms() < 50) continue;
		lipids++;
		const auto a= ref.orderParameter(id), b= conf.orderParameter(id);
		for(size_t i= 0; i < a.size(); i++)
			for(size_t j= 0; j < a[i].size(); j++) CHECK(b[i][j] == Approx(a[i][j]).margin(5e-3));
	}
	CHECK(lipids > 0);
	std::remove("rotated_lipid.pdb");
}
