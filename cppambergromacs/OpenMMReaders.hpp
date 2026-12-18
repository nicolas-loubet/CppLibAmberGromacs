#ifndef OPENMM_READERS_HPP
#define OPENMM_READERS_HPP

/**
 * Version: December 2026
 * Author: Nicolás Loubet
 *
 * OpenMM support, following the same TopolInfo conventions as AmberReaders.hpp:
 *   - atom_type_name_charge_mass has ONE entry per real molecule (not per distinct
 *     molecule type), tuple = (type, atom name, charge [e], mass)
 *   - with the map layout, atom keys are 0-based
 *   - epsilon in kJ/mol, sigma in Angstrom
 *
 * Two readers:
 *   - OpenMMCoordinateReader: reads a .dcd trajectory. It works with ANY TopolInfo that
 *     follows those conventions, in particular the one built by AmberTopologyReader
 *     from a .prmtop/.parm7 (recommended: ProgramFormat::AMBER topology + OPENMM coordinates).
 *   - OpenMMTopologyReader: alternative when there is no prmtop; builds the same kind
 *     of TopolInfo from topology.pdb + system.xml.
 */

#include "ReaderInterfaces.hpp"
#include <string>
#include <fstream>
#include <sstream>
#include <cmath>
#include <numeric>
#include <cstdint>
#include <stdexcept>
#include <iostream>

// =============================================================================
//  SAFE CONVERSIONS
// =============================================================================

/**
 * stoi / RealParser with context: on failure the error says WHAT text could not be converted.
 */
inline int openmm_to_int(const std::string& text, const std::string& context) {
	try { return std::stoi(text); }
	catch(const std::exception&) { throw std::runtime_error("OpenMM: cannot convert '" + text + "' to int (" + context + ")"); }
}

inline Real openmm_to_real(const std::string& text, const std::string& context) {
	try { return RealParser(text); }
	catch(const std::exception&) { throw std::runtime_error("OpenMM: cannot convert '" + text + "' to real (" + context + ")"); }
}

// =============================================================================
//  TOPOLOGY READER (topology.pdb + system.xml)
// =============================================================================

class OpenMMTopologyReader: public TopologyReader {
	private:

		struct PdbAtom {
			string resName;
			string resSeq;   // kept as text: >9999 residues may use hybrid-36 ('A000'), not a plain int
			string atomName;
			string element;
		};

		struct XmlTag {
			string name;
			map<string,string> attrs;
			bool closing= false;
			bool self_closing= false;
		};

		struct XmlData {
			vector<Real> mass;                   // top-level <Particles>
			vector<map<string,string>> nb;       // <NonbondedForce> <Particles>: q, sig, eps
			vector<pair<int,int>> links;         // <Bond> + <Constraint>
			PBCBox box;                          // Angstrom
		};

		// =====================================================================
		//  XML / PDB READERS
		// =====================================================================

		/**
		 * Parses the first tag of a line: <Name a="1" b="2"/>, <Name>, </Name>.
		 * Assumes one tag per line, as written by OpenMM's XmlSerializer.
		 */
		inline bool parse_tag(const string& line, XmlTag& t) const {
			size_t p= line.find('<');
			if(p == string::npos) return false;
			p++;
			t= XmlTag();
			if(p < line.size() && line[p] == '/') { t.closing= true; p++; }
			if(p < line.size() && (line[p] == '?' || line[p] == '!')) return false;

			size_t e= p;
			while(e < line.size() && !isspace((unsigned char)line[e]) && line[e] != '/' && line[e] != '>') e++;
			t.name= line.substr(p, e-p);

			size_t close= line.find('>', e);
			if(close == string::npos) close= line.size();
			if(close >= 1 && line[close-1] == '/') t.self_closing= true;

			size_t q= e;
			while(q < close) {
				size_t eq= line.find('=', q);
				if(eq == string::npos || eq >= close) break;
				size_t ks= eq;
				while(ks > q && !isspace((unsigned char)line[ks-1])) ks--;
				size_t v1= line.find('"', eq);
				if(v1 == string::npos) break;
				size_t v2= line.find('"', v1+1);
				if(v2 == string::npos) break;
				t.attrs[line.substr(ks, eq-ks)]= line.substr(v1+1, v2-v1-1);
				q= v2+1;
			}
			return true;
		}

		/**
		 * Single pass over system.xml: masses, NonbondedForce parameters,
		 * bonds/constraints (to rebuild molecules) and periodic box.
		 */
		inline XmlData read_system_xml(const string& filename) const {
			ifstream file(filename);
			if(!file.is_open()) throw runtime_error("OpenMMTopologyReader: cannot open file " + filename);

			enum class Mode { NONE, SYSTEM_PARTICLES, NB_PARTICLES };
			Mode mode= Mode::NONE;
			string current_force;
			XmlData data;
			double box_v[3][3]= {{0,0,0},{0,0,0},{0,0,0}}; // <A>, <B>, <C> of <PeriodicBoxVectors> (nm)

			string line;
			XmlTag t;
			long long line_number= 0;
			while(getline(file, line)) {
				line_number++;
				if(!parse_tag(line, t)) continue;
				const string where= filename + " line " + to_string(line_number) + ": " + line;

				if(t.name == "Force") {
					if(t.closing) current_force.clear();
					else if(!t.self_closing) current_force= t.attrs.count("type") ? t.attrs["type"] : t.attrs["name"];
				}
				else if(t.name == "Particles") {
					if(t.closing) mode= Mode::NONE;
					else if(current_force.empty()) mode= Mode::SYSTEM_PARTICLES;
					else if(current_force == "NonbondedForce") mode= Mode::NB_PARTICLES;
				}
				else if(t.name == "Particle" && !t.closing) {
					if(mode == Mode::SYSTEM_PARTICLES) data.mass.push_back(t.attrs.count("mass") ? openmm_to_real(t.attrs["mass"], where) : (Real)0);
					else if(mode == Mode::NB_PARTICLES) data.nb.push_back(t.attrs);
				}
				else if((t.name == "Constraint" || t.name == "Bond") && !t.closing) {
					if(t.attrs.count("p1") && t.attrs.count("p2"))
						data.links.emplace_back(openmm_to_int(t.attrs["p1"], where), openmm_to_int(t.attrs["p2"], where));
				}
				else if((t.name == "A" || t.name == "B" || t.name == "C") && !t.closing) {
					const int row= t.name[0] - 'A';
					if(t.attrs.count("x")) box_v[row][0]= openmm_to_real(t.attrs["x"], where);
					if(t.attrs.count("y")) box_v[row][1]= openmm_to_real(t.attrs["y"], where);
					if(t.attrs.count("z")) box_v[row][2]= openmm_to_real(t.attrs["z"], where);
				}
			}
			data.box= boxFromPeriodicVectors(box_v);
			return data;
		}

		inline vector<PdbAtom> read_pdb_atoms(const string& filename) const {
			ifstream file(filename);
			if(!file.is_open()) throw runtime_error("OpenMMTopologyReader: cannot open file " + filename);
			vector<PdbAtom> atoms;
			string line;
			while(getline(file, line)) {
				if(line.rfind("ATOM  ", 0) != 0 && line.rfind("HETATM", 0) != 0) continue;
				if(line.size() < 26) continue;
				PdbAtom a;
				a.atomName= ToolKit::strip(line.substr(12, 4));
				a.resName = ToolKit::strip(line.substr(17, 4));
				a.resSeq  = ToolKit::strip(line.substr(22, 5)); // cols 23-27: resSeq + insertion code
				a.element = (line.size() >= 78) ? ToolKit::strip(line.substr(76, 2)) : "";
				atoms.push_back(a);
			}
			if(atoms.empty()) throw runtime_error("OpenMMTopologyReader: no ATOM/HETATM records in " + filename);
			return atoms;
		}

		// =====================================================================
		//  HELPERS
		// =====================================================================

		inline int find_root(vector<int>& parent, int x) const {
			while(parent[x] != x) { parent[x]= parent[parent[x]]; x= parent[x]; }
			return x;
		}

		/**
		 * Atomic number from the PDB element column; falls back to the atom name
		 * (two letters only for lone ions, so that "CA" is not calcium in a protein).
		 */
		inline int atomic_number(const PdbAtom& a, bool lone_atom) const {
			string el= a.element;
			transform(el.begin(), el.end(), el.begin(), ::toupper);
			if(!el.empty() && periodic_table.count(el)) return periodic_table.at(el);
			string nm= a.atomName;
			transform(nm.begin(), nm.end(), nm.begin(), ::toupper);
			if(lone_atom && nm.size() >= 2 && periodic_table.count(nm.substr(0,2))) return periodic_table.at(nm.substr(0,2));
			if(!nm.empty() && periodic_table.count(nm.substr(0,1))) return periodic_table.at(nm.substr(0,1));
			return -1;
		}

	public:
		/**
		 * Periodic box from the <PeriodicBoxVectors> of system.xml (rows A, B, C, in nm) in Angstrom.
		 * - Without USE_TRICLINIC_PBC only the diagonal (A.x, B.y, C.z) is used (orthorhombic box), as always.
		 * - With USE_TRICLINIC_PBC the full lower-triangular matrix is used. OpenMM keeps the vectors in
		 *   reduced form, A=(ax,0,0) and B=(bx,by,0); vectors that are not in that form are rejected.
		 * @throws runtime_error if the vectors are not in OpenMM's reduced form (USE_TRICLINIC_PBC only)
		 */
		static PBCBox boxFromPeriodicVectors(const double v[3][3]) {
#ifndef USE_TRICLINIC_PBC
			return Vector(v[0][0]*10, v[1][1]*10, v[2][2]*10); // nm -> Angstrom
#else
			const double NM_TO_A= 10.0;
			if(!(v[0][0] > 0 && v[1][1] > 0 && v[2][2] > 0)) return PBCBox(Vector(v[0][0]*NM_TO_A, v[1][1]*NM_TO_A, v[2][2]*NM_TO_A)); // no periodic box
			const double tol= 1e-6 * v[0][0];
			if(std::fabs(v[0][1]) > tol || std::fabs(v[0][2]) > tol || std::fabs(v[1][2]) > tol)
				throw runtime_error("OpenMMTopologyReader: the box vectors are not in OpenMM's reduced form (A=(ax,0,0), B=(bx,by,0))");
			return PBCBox::fromLowerTriangular(v[0][0]*NM_TO_A, v[1][0]*NM_TO_A, v[1][1]*NM_TO_A, v[2][0]*NM_TO_A, v[2][1]*NM_TO_A, v[2][2]*NM_TO_A);
#endif
		}

		/**
		 * Reads an OpenMM system and returns a TopolInfo with the same conventions as AmberTopologyReader.
		 * @param filename  topology.pdb (residue/atom names, elements)
		 * @param filename2 system.xml   (masses, charges, LJ, bonds, constraints, box)
		 * Atom order must be identical in both files and in the .dcd.
		 * Molecules are the connected components of bonds + constraints.
		 */
		TopolInfo readTopology(const string& filename, const string& filename2= "") const override {
			if(filename2.empty())
				throw runtime_error("OpenMMTopologyReader: needs two files, readTopology(\"topology.pdb\", \"system.xml\")");

			TopolInfo topology;
			vector<PdbAtom> pdb= read_pdb_atoms(filename);
			XmlData xml= read_system_xml(filename2);
			const int natom= (int)pdb.size();

			if((int)xml.mass.size() != natom)
				throw runtime_error("OpenMMTopologyReader: system.xml has " + to_string(xml.mass.size()) + " particles, topology.pdb has " + to_string(natom) + " atoms");
			if(!xml.nb.empty() && (int)xml.nb.size() != natom)
				throw runtime_error("OpenMMTopologyReader: NonbondedForce has " + to_string(xml.nb.size()) + " particles, expected " + to_string(natom));


			// ---- molecules: connected components of bonds + constraints ----
			vector<int> parent(natom);
			iota(parent.begin(), parent.end(), 0);
			for(const auto& [a, b]: xml.links) {
				if(a < 0 || b < 0 || a >= natom || b >= natom) throw runtime_error("OpenMMTopologyReader: bond/constraint index out of range");
				parent[find_root(parent, a)]= find_root(parent, b);
			}
			vector<int> root(natom), comp_size(natom, 0);
			for(int i= 0; i < natom; i++) { root[i]= find_root(parent, i); comp_size[root[i]]++; }

			// ---- synthesized atom types: one per unique (Z, epsilon, sigma) ----
			map<string,string> type_of_key;
			map<string,int>    type_Z;
			map<string,pair<Real,Real>> type_LJ; // diagonal, kJ/mol and Angstrom
			auto type_for= [&](int i, int Z) {
				string eps= (xml.nb.empty() || !xml.nb[i].count("eps")) ? "" : xml.nb[i].at("eps");
				string sig= (xml.nb.empty() || !xml.nb[i].count("sig")) ? "" : xml.nb[i].at("sig");
				string key= to_string(Z) + "|" + eps + "|" + sig;
				auto it= type_of_key.find(key);
				if(it != type_of_key.end()) return it->second;
				string type= (Z > 0 ? "Z" + to_string(Z) : string("X")) + "_" + to_string(type_of_key.size());
				type_of_key[key]= type;
				type_Z[type]= Z;
				if(!eps.empty() && !sig.empty()) type_LJ[type]= {openmm_to_real(eps, "NonbondedForce eps of atom " + to_string(i)), openmm_to_real(sig, "NonbondedForce sig of atom " + to_string(i))*10}; // nm -> Angstrom
				return type;
			};

			map<string,string> name_type;
			int num_molecules= 0, first_solvent= -1;

			for(int i= 0; i < natom; ) {
				const int sz= comp_size[root[i]];
				for(int k= 1; k < sz; k++)
					if(i+k >= natom || root[i+k] != root[i])
						throw runtime_error("OpenMMTopologyReader: molecule starting at atom " + to_string(i) + " is not contiguous in atom order");

				bool one_residue= true;
				for(int k= 1; k < sz; k++)
					if(pdb[i+k].resSeq != pdb[i].resSeq || pdb[i+k].resName != pdb[i].resName) one_residue= false;

#ifdef USE_VECTOR_TOPOLOGY
				vector<tuple<string,string,Real,Real>> mol_atoms;
				mol_atoms.reserve(sz);
#else
				map<int,tuple<string,string,Real,Real>> mol_atoms;
#endif
				vector<int> Zs;
				for(int k= 0; k < sz; k++) {
					const PdbAtom& pa= pdb[i+k];
					int Z= atomic_number(pa, sz == 1);
					Zs.push_back(Z);
					string type= type_for(i+k, Z);
					Real q= (!xml.nb.empty() && xml.nb[i+k].count("q")) ? openmm_to_real(xml.nb[i+k].at("q"), "NonbondedForce q of atom " + to_string(i+k)) : (Real)0;
#ifdef USE_VECTOR_TOPOLOGY
					mol_atoms.emplace_back(type, pa.atomName, q, xml.mass[i+k]);
#else
					mol_atoms[k]= make_tuple(type, pa.atomName, q, xml.mass[i+k]);
#endif
					name_type[pa.atomName]= type;
				}

				// Informative per-name counters (Amber does not fill them, harmless)
				string name= one_residue ? pdb[i].resName : "POLY";
				topology.number_of_each_different_molecule[name]++;
				topology.number_of_atoms_per_different_molecule[name]= sz;

				// First water-like molecule (O,H,H) marks the start of the solvent
				if(first_solvent < 0 && sz == 3 && Zs[0] == 8 && Zs[1] == 1 && Zs[2] == 1) first_solvent= num_molecules;

				topology.atom_type_name_charge_mass.push_back(move(mol_atoms));
				num_molecules++;
				i+= sz;
			}

			// ---- special_interaction: Lorentz-Berthelot for every type pair (ij and ji), as the prmtop matrix ----
			for(const auto& [ti, pi]: type_LJ)
				for(const auto& [tj, pj]: type_LJ)
					topology.special_interaction[make_pair(ti, tj)]= {sqrt(pi.first*pj.first), (pi.second+pj.second)/2};

			topology.num_molecules         = num_molecules;
			topology.num_solutes           = (first_solvent < 0) ? num_molecules : first_solvent;
			topology.num_solvents          = num_molecules - topology.num_solutes;
			topology.total_number_of_atoms = natom;
			topology.type_Z                = type_Z;
			topology.name_type             = name_type;
			topology.type_LJparam          = type_LJ;
			topology.default_system_bounds = xml.box;
			return topology;
		}
};

// =============================================================================
//  COORDINATE READER (.dcd)
// =============================================================================

/**
 * Reads one frame of an OpenMM .dcd trajectory (CHARMM/NAMD binary format written by
 * OpenMM's DCDReporter). The frame is chosen with setFrame()/incFrame().
 *
 * The .dcd only has coordinates (+ optional cell, in Angstrom), so molecules come from
 * topol_info: molecule m takes the next atom_type_name_charge_mass[m].size() atoms of
 * the frame, exactly the way AmberTopologyReader lays them out. Atom order in the
 * .dcd must match the topology.
 * A molecule is built as Water when it has 3 atoms with Z = 8,1,1 (the .dcd has no
 * residue names, unlike the PDB read by AmberCoordinateReader).
 */
class OpenMMCoordinateReader: public CoordinateReader {
	private:

		inline static int32_t read_marker(ifstream& file) {
			int32_t m= 0;
			file.read(reinterpret_cast<char*>(&m), sizeof(m));
			if(!file) throw runtime_error("OpenMMCoordinateReader: unexpected end of file");
			return m;
		}

		/**
		 * Fortran unformatted record: [size][payload][size].
		 */
		inline static void read_record(ifstream& file, char* buf, size_t n) {
			int32_t m1= read_marker(file);
			if((size_t)m1 != n) throw runtime_error("OpenMMCoordinateReader: unexpected record size (corrupt file or not a DCD)");
			file.read(buf, n);
			if(read_marker(file) != m1) throw runtime_error("OpenMMCoordinateReader: mismatched record markers (corrupt file)");
		}

		template<typename AtomData>
		inline bool is_water(const AtomData& atom_data, const TopolInfo& topol_info) const {
			if(atom_data.size() != 3) return false;
			return topol_info.type_Z.at(get<0>(atom_data.at(0))) == 8 &&
			       topol_info.type_Z.at(get<0>(atom_data.at(1))) == 1 &&
			       topol_info.type_Z.at(get<0>(atom_data.at(2))) == 1;
		}

	public:
		struct DCDHeader {
			int32_t   natoms= 0;
			int64_t   nframes= 0;
			bool      has_cell= false;
			streamoff first_frame_pos= 0;
			streamoff frame_size= 0;
		};

		/**
		 * Parses the header. The number of frames is computed from the file size, because the
		 * counter stored in the header can be stale (truncated or still-running trajectories).
		 */
		inline static DCDHeader read_header(ifstream& file) {
			DCDHeader h;
			file.clear();
			file.seekg(0);

			char magic[4];
			int32_t icntrl[20];
			if(read_marker(file) != 84) throw runtime_error("OpenMMCoordinateReader: bad first record (not a DCD file)");
			file.read(magic, 4);
			if(string(magic, 4) != "CORD") throw runtime_error("OpenMMCoordinateReader: missing 'CORD' magic (not a DCD file)");
			file.read(reinterpret_cast<char*>(icntrl), sizeof(icntrl));
			if(read_marker(file) != 84) throw runtime_error("OpenMMCoordinateReader: mismatched markers in header");
			h.has_cell= (icntrl[10] != 0);

			int32_t title_size= read_marker(file);
			file.seekg(title_size, ios::cur);
			if(read_marker(file) != title_size) throw runtime_error("OpenMMCoordinateReader: mismatched markers in title");

			int32_t natoms= 0;
			read_record(file, reinterpret_cast<char*>(&natoms), 4);
			h.natoms= natoms;
			h.first_frame_pos= file.tellg();
			h.frame_size= (h.has_cell ? 4 + 48 + 4 : 0) + 3 * (streamoff)(4 + 4*(streamoff)natoms + 4);

			file.seekg(0, ios::end);
			streamoff total= file.tellg();
			h.nframes= (total - h.first_frame_pos) / h.frame_size;
			return h;
		}

		OpenMMCoordinateReader()= default;

		/**
		 * Periodic box from the unit cell of a .dcd frame (CHARMM packing: a, gamma, b, beta, alpha, c; lengths in Angstrom).
		 * - Without USE_TRICLINIC_PBC only the lengths are used (orthorhombic box), as always.
		 * - With USE_TRICLINIC_PBC the angles are used too. CHARMM/NAMD/OpenMM store cos(angle); other writers store
		 *   degrees: if the three values are within [-1,1] they are taken as cosines (the usual heuristic).
		 * @throws runtime_error if the cell does not define a valid box (USE_TRICLINIC_PBC only)
		 */
		static PBCBox boxFromDcdCell(const double cell[6]) {
#ifndef USE_TRICLINIC_PBC
			return Vector((Real)cell[0], (Real)cell[2], (Real)cell[5]);
#else
			const double a= cell[0], b= cell[2], c= cell[5];
			if(!(a > 0 && b > 0 && c > 0)) return PBCBox(Vector(a, b, c)); // frame without box
			double ang[3]= { cell[4], cell[3], cell[1] }; // alpha, beta, gamma
			if(std::fabs(ang[0]) <= 1 && std::fabs(ang[1]) <= 1 && std::fabs(ang[2]) <= 1)
				for(double& v: ang) v= std::acos(v) * 180.0 / Vector::PI;
			if(std::fabs(ang[0] - 90) < 1e-4 && std::fabs(ang[1] - 90) < 1e-4 && std::fabs(ang[2] - 90) < 1e-4)
				return PBCBox(Vector(a, b, c));
			try { return PBCBox::fromAngles(a, b, c, ang[0], ang[1], ang[2]); }
			catch(const std::invalid_argument&) { throw runtime_error("OpenMMCoordinateReader: the unit cell of the .dcd does not define a valid box"); }
#endif
		}

		/**
		 * Number of complete frames in a .dcd file.
		 */
		static int64_t countFrames(const string& filename) {
			ifstream file(filename, ios::binary);
			if(!file.is_open()) throw runtime_error("OpenMMCoordinateReader: cannot open file " + filename);
			return read_header(file).nframes;
		}

		bool readCoordinates(const string& filename, const TopolInfo& topol_info, Molecule** molecs, PBCBox& bounds) const override {
			ifstream f(filename, ios::binary);
			if(!f.is_open()) { cout << "Failed to open file " << filename << endl; return false; }
			if(!molecs) return false;

			DCDHeader h= read_header(f);
			if(h.natoms != topol_info.total_number_of_atoms)
				throw runtime_error("OpenMMCoordinateReader: " + to_string(h.natoms) + " atoms in the .dcd, " + to_string(topol_info.total_number_of_atoms) + " in the topology");
			if(i_frame < 0 || i_frame >= h.nframes)
				throw runtime_error("OpenMMCoordinateReader: frame " + to_string(i_frame) + " out of range (the .dcd has " + to_string(h.nframes) + ")");

			long long atoms_in_topology= 0;
			for(int mol= 0; mol < topol_info.num_molecules; mol++)
				atoms_in_topology+= (long long)topol_info.atom_type_name_charge_mass[mol].size();
			if(atoms_in_topology != h.natoms)
				throw runtime_error("OpenMMCoordinateReader: molecules in the topology add up to " + to_string(atoms_in_topology) + " atoms, the .dcd has " + to_string(h.natoms));

			f.seekg(h.first_frame_pos + h.frame_size * (streamoff)i_frame);

			if(h.has_cell) {
				double cell[6]; // CHARMM packing: a, gamma, b, beta, alpha, c (lengths in Angstrom)
				read_record(f, reinterpret_cast<char*>(cell), sizeof(cell));
				bounds= boxFromDcdCell(cell);
			}
			else bounds= topol_info.default_system_bounds;

			vector<float> xs(h.natoms), ys(h.natoms), zs(h.natoms);
			read_record(f, reinterpret_cast<char*>(xs.data()), 4*(size_t)h.natoms);
			read_record(f, reinterpret_cast<char*>(ys.data()), 4*(size_t)h.natoms);
			read_record(f, reinterpret_cast<char*>(zs.data()), 4*(size_t)h.natoms);
			f.close();

			int global_atom_idx= 0;
			for(int mol= 0; mol < topol_info.num_molecules; mol++) {
				const auto& atom_data= topol_info.atom_type_name_charge_mass[mol];
				int n= (int)atom_data.size();
				Atom* atoms= new Atom[n];
				for(int j= 0; j < n; j++, global_atom_idx++) {
					const auto& [type, name, charge, mass]= atom_data.at(j);
					const auto& [epsilon, sigma]= topol_info.type_LJparam.at(type);
					int Z= topol_info.type_Z.at(type);
					atoms[j]= Atom(Vector((Real)xs[global_atom_idx], (Real)ys[global_atom_idx], (Real)zs[global_atom_idx]),
					               global_atom_idx+1, mass, charge, epsilon, sigma, Z, type);
				}
				if(is_water(atom_data, topol_info)) molecs[mol]= new Water(mol+1, atoms, n);
				else                                molecs[mol]= new Molecule(mol+1, atoms, n);
			}
			return true;
		}
};

#endif // OPENMM_READERS_HPP
