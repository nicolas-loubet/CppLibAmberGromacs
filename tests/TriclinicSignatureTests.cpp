#include "catch.hpp"
#include "../cppambergromacs/CppLibAmberGromacs.hpp"

TEST_CASE("Perfect tetrahedron of a water split by the box boundary", "[PBC][Geometrics]") {
	const PBCBox box(Vector(20, 20, 20));
	const Vector O(0.2,5,5), H1(1.157,5,5), H2(-0.040,5.927,5);
	const auto whole= Geometrics::getPerfectTetrahedron(O, H1, H2, box).toVector();
	for(const Vector& shift: {Vector(20,0,0), Vector(0,-20,0), Vector(20,20,-20)}) {
		const auto split= Geometrics::getPerfectTetrahedron(O, H1, H2+shift, box).toVector();
		for(int i= 0; i < 4; i++) CHECK(distanceWithoutPBC(whole[i], split[i]) < 1e-3);
	}
}
