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

#ifdef USE_TRICLINIC_PBC
static Water* makeWater(int id, const Vector& shift) {
	Atom* a= new Atom[3]{
		Atom(Vector(1,1,1)+shift,      1, 16.0, -0.8, 0.65, 3.16, 8, "OW"),
		Atom(Vector(1.96,1,1)+shift,   2,  1.0,  0.4, 0.0,  0.0,  1, "HW"),
		Atom(Vector(0.76,1.93,1)+shift,3,  1.0,  0.4, 0.0,  0.0,  1, "HW")};
	return new Water(id, a, 3);
}

TEST_CASE("Triclinic box is not degraded to orthorhombic by any signature", "[PBC][Triclinic]") {
	const PBCBox box= PBCBox::fromAngles(10, 10, 10, 109.471219, 109.471219, 109.471219);
	const Vector latt(box.bx, box.by, 0); // lattice vector b: translating by it changes nothing
	Water *w1= makeWater(1, Vector()), *w2= makeWater(2, Vector(2.8,0.3,0.2)), *w2i= makeWater(2, Vector(2.8,0.3,0.2)+latt);

	CHECK(w1->distanceTo(*w2i, box) == Approx(w1->distanceTo(*w2, box)).margin(1e-4));
	CHECK(w1->potentialWith(*w2i, box) == Approx(w1->potentialWith(*w2, box)).margin(1e-2));
	CHECK(w1->isHB(*w2i, box) == w1->isHB(*w2, box));
	CHECK(w1->getAtom(1).getCoulombPotential(w2i->getAtom(2), box) == Approx(w1->getAtom(1).getCoulombPotential(w2->getAtom(2), box)).margin(1e-2));

	Atom* pair_atoms= new Atom[2]{w1->getAtom(1), w1->getAtom(2)};
	pair_atoms[1].setPosition(pair_atoms[1].getPosition() + latt);
	Molecule split(3, pair_atoms, 2);
	CHECK(split.findNearbyAtoms(1, 1.2, box).size() == 1);

	const Vector O= w1->getAtom(1).getPosition(), H1= w1->getAtom(2).getPosition(), H2= w1->getAtom(3).getPosition();
	Vector* fixed= Geometrics::checkPBC(O, H1+latt, H2, box);
	CHECK(distanceWithoutPBC(fixed[1], H1) < 1e-4);
	delete[] fixed;
	auto t= Geometrics::getPerfectTetrahedron(O, H1, H2, box).toVector();
	auto ti= Geometrics::getPerfectTetrahedron(O, H1+latt, H2, box).toVector();
	for(int i= 0; i < 4; i++) CHECK(distanceWithoutPBC(t[i], ti[i]) < 1e-3);
	Geometrics::Line line(Vector(1,0,0), O);
	const Vector P(2,3,1);
	CHECK(Geometrics::distanceToLine(line, P+latt, box) == Approx(Geometrics::distanceToLine(line, P, box)).margin(1e-3));
	delete w1; delete w2; delete w2i;
}
#endif
