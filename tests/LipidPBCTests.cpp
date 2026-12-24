#include "catch.hpp"
#include "../cppambergromacs/CppLibAmberGromacs.hpp"
#include <cstdio>
#include <fstream>

TEST_CASE("Lipid order parameter with C-H bonds split by the box boundary", "[PBC][Lipid]") {
	TopolInfo topol= ReaderFactory::createTopologyReader(ReaderFactory::ProgramFormat::AMBER)->readTopology("../files/amber.prmtop");
	CoordinateReader* reader= ReaderFactory::createCoordinateReader(ReaderFactory::ProgramFormat::AMBER);
	const string pdb= "../files/amber_frame_1.pdb", file= "split_lipid.pdb";
	ConfigurationLipid ref(reader, pdb, topol);
	const Vector L= ref.getBounds();

	{ // same frame with every hydrogen moved to a neighbouring periodic image
		ifstream in(pdb); ofstream out(file);
		string line;
		while(getline(in, line)) {
			if((line.rfind("ATOM", 0) == 0 || line.rfind("HETATM", 0) == 0) && line.substr(12,4).find_first_not_of(" 0123456789") != string::npos
			   && line[line.substr(12,4).find_first_not_of(" 0123456789") + 12] == 'H') {
				char buf[25];
				snprintf(buf, sizeof(buf), "%8.3f%8.3f%8.3f", std::stof(line.substr(30,8))+L.x, std::stof(line.substr(38,8))-L.y, std::stof(line.substr(46,8))+L.z);
				line.replace(30, 24, buf);
			}
			out << line << '\n';
		}
	}
	ConfigurationLipid split(reader, file, topol);

	int lipids= 0;
	for(int id= 1; id <= ref.getNMolec() && lipids < 20; id++) {
		if(ref.getMolec(id).getNAtoms() < 50) continue;
		lipids++;
		const auto a= ref.orderParameter(id), b= split.orderParameter(id);
		for(size_t i= 0; i < a.size(); i++)
			for(size_t j= 0; j < a[i].size(); j++) CHECK(b[i][j] == Approx(a[i][j]).margin(5e-3));
	}
	CHECK(lipids > 0);
	std::remove(file.c_str());
}
