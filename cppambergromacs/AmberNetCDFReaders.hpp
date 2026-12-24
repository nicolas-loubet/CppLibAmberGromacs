#ifndef AMBER_NETCDF_READERS_HPP
#define AMBER_NETCDF_READERS_HPP

#include "ReaderInterfaces.hpp"
#include <cstdint>
#include <cstring>
#include <fstream>

/**
 * Reads one frame of an AMBER NetCDF trajectory (.nc, .crd, .mdcrd written with ioutfm=1, or by cpptraj),
 * in the NetCDF classic formats (CDF-1 and 64-bit offset, CDF-2).
 */
class AmberNetCDFCoordinateReader: public CoordinateReader {
	public:
		struct Variable {
			bool     present= false;
			uint32_t type= 0;      // NC_FLOAT= 5, NC_DOUBLE= 6
			uint64_t begin= 0;     // position of the first record
			double   scale= 1.0;   // scale_factor attribute
		};

		struct Header {
			int      version= 0;    // 1 (classic) or 2 (64-bit offset)
			uint32_t natoms= 0;
			uint64_t nframes= 0;    // complete frames
			uint64_t frame_size= 0; // bytes per record
			Variable coordinates, cell_lengths, cell_angles;
		};

	private:
		static constexpr uint32_t NC_DIMENSION= 0x0A, NC_VARIABLE= 0x0B, NC_ATTRIBUTE= 0x0C;
		static constexpr uint32_t NC_FLOAT= 5, NC_DOUBLE= 6;

		static void fail(const string& what) { throw runtime_error("AmberNetCDFCoordinateReader: " + what); }

		static void readBytes(ifstream& f, void* out, size_t n) {
			f.read(static_cast<char*>(out), n);
			if(!f) fail("unexpected end of file");
		}

		/** Big-endian unsigned integer of n bytes */
		static uint64_t decode(const unsigned char* p, int n) {
			uint64_t v= 0;
			for(int i= 0; i < n; i++) v= (v << 8) | p[i];
			return v;
		}

		static uint64_t readUInt(ifstream& f, int n= 4) {
			unsigned char b[8];
			readBytes(f, b, n);
			return decode(b, n);
		}

		static uint32_t typeSize(uint32_t type) {
			switch(type) {
				case 1: case 2: return 1; // byte, char
				case 3: return 2;         // short
				case 4: case NC_FLOAT: return 4;
				case NC_DOUBLE: return 8;
				default: fail("unknown NetCDF type"); return 0;
			}
		}

		static string readName(ifstream& f) {
			const uint64_t n= readUInt(f);
			if(n > 4096) fail("corrupt header");
			string s((n + 3) / 4 * 4, '\0'); // padded to 4 bytes
			if(!s.empty()) readBytes(f, &s[0], s.size());
			s.resize(n);
			return s;
		}

		/** Number of elements of a header list (an absent list is written as two zeros) */
		static uint64_t readListSize(ifstream& f, uint32_t expected_tag) {
			const uint64_t tag= readUInt(f), n= readUInt(f);
			if((tag != expected_tag && !(tag == 0 && n == 0)) || n > 100000) fail("corrupt header");
			return n;
		}

		static double toDouble(const unsigned char* p, uint32_t type) {
			if(type == NC_FLOAT) {
				const uint32_t u= (uint32_t)decode(p, 4);
				float v; memcpy(&v, &u, 4);
				return v;
			}
			const uint64_t u= decode(p, 8);
			double v; memcpy(&v, &u, 8);
			return v;
		}

		/** Reads an attribute list, returning the value of scale_factor (1 if there is none) */
		static double readAttributes(ifstream& f) {
			double scale= 1.0;
			const uint64_t n= readListSize(f, NC_ATTRIBUTE);
			for(uint64_t i= 0; i < n; i++) {
				const string name= readName(f);
				const uint32_t type= (uint32_t)readUInt(f);
				const uint64_t bytes= readUInt(f) * typeSize(type), padded= (bytes + 3) / 4 * 4;
				if(name == "scale_factor" && (type == NC_FLOAT || type == NC_DOUBLE) && bytes == typeSize(type)) {
					unsigned char b[8];
					readBytes(f, b, padded);
					scale= toDouble(b, type);
				}
				else f.seekg(padded, ios::cur);
			}
			return scale;
		}

		/** @return `count` values of the variable at the given frame */
		static vector<double> readRecord(ifstream& f, const Header& h, const Variable& var, uint64_t frame, size_t count) {
			const uint32_t size= typeSize(var.type);
			vector<unsigned char> raw(count * size);
			f.seekg((streamoff)(var.begin + frame * h.frame_size));
			readBytes(f, raw.data(), raw.size());
			vector<double> values(count);
			for(size_t i= 0; i < count; i++) values[i]= toDouble(&raw[i*size], var.type) * var.scale;
			return values;
		}

		static PBCBox makeBox(const vector<double>& len, const vector<double>& ang) {
			const bool ortho= std::fabs(ang[0]-90) < 1e-3 && std::fabs(ang[1]-90) < 1e-3 && std::fabs(ang[2]-90) < 1e-3;
			if(ortho) return PBCBox(Vector(len[0], len[1], len[2]));
#ifdef USE_TRICLINIC_PBC
			return PBCBox::fromAngles(len[0], len[1], len[2], ang[0], ang[1], ang[2]);
#else
			fail("the box is not orthorhombic: compile with -DUSE_TRICLINIC_PBC");
			return PBCBox();
#endif
		}

		static bool isWater(const vector<Atom>& atoms) {
			const size_t n= atoms.size();
			return (n == 3 || (n == 4 && atoms[3].getMass() == 0)) &&
			       atoms[0].getZ() == 8 && atoms[1].getZ() == 1 && atoms[2].getZ() == 1;
		}

	public:
		AmberNetCDFCoordinateReader()= default;

		/** Parses the header of an open file */
		static Header readHeader(ifstream& f) {
			Header h;
			f.clear();
			f.seekg(0);
			unsigned char magic[4];
			readBytes(f, magic, 4);
			if(memcmp(magic, "\x89HDF", 4) == 0) fail("NetCDF-4 (HDF5) is not supported; convert it with cpptraj (trajout file.nc netcdf)");
			if(memcmp(magic, "CDF", 3) != 0 || (magic[3] != 1 && magic[3] != 2)) fail("not a NetCDF classic or 64-bit offset file");
			h.version= magic[3];
			const uint64_t numrecs= readUInt(f);

			vector<pair<string,uint64_t>> dims;
			for(uint64_t n= readListSize(f, NC_DIMENSION), i= 0; i < n; i++) {
				const string name= readName(f);
				const uint64_t size= readUInt(f);
				dims.emplace_back(name, size);
				if(name == "atom") h.natoms= (uint32_t)size;
			}
			readAttributes(f); // global attributes

			uint64_t first_record= UINT64_MAX;
			for(uint64_t n= readListSize(f, NC_VARIABLE), i= 0; i < n; i++) {
				const string name= readName(f);
				const uint64_t ndims= readUInt(f);
				if(ndims > 16) fail("corrupt header");
				vector<uint64_t> ids(ndims);
				for(auto& id: ids) if((id= readUInt(f)) >= dims.size()) fail("corrupt header");
				Variable v;
				v.present= true;
				v.scale= readAttributes(f);
				v.type= (uint32_t)readUInt(f);
				const uint64_t vsize= readUInt(f);
				v.begin= readUInt(f, h.version == 1 ? 4 : 8);
				if(ids.empty() || dims[ids[0]].second != 0) continue; // not a record (per frame) variable
				h.frame_size+= vsize;
				first_record= std::min(first_record, v.begin);
				if(name == "coordinates")       h.coordinates= v;
				else if(name == "cell_lengths") h.cell_lengths= v;
				else if(name == "cell_angles")  h.cell_angles= v;
			}
			if(!h.natoms || !h.coordinates.present || !h.frame_size) fail("not an AMBER trajectory (no coordinates)");
			for(const Variable* v: {&h.coordinates, &h.cell_lengths, &h.cell_angles})
				if(v->present && v->type != NC_FLOAT && v->type != NC_DOUBLE) fail("unexpected variable type");

			// The counter in the header may be stale (running or truncated simulation)
			f.seekg(0, ios::end);
			const uint64_t total= (uint64_t)f.tellg();
			h.nframes= total > first_record ? (total - first_record) / h.frame_size : 0;
			if(numrecs != 0xFFFFFFFFu) h.nframes= std::min(h.nframes, numrecs);
			return h;
		}

		/** Number of complete frames in the trajectory */
		static int64_t countFrames(const string& filename) {
			ifstream f(filename, ios::binary);
			if(!f.is_open()) fail("cannot open file " + filename);
			return (int64_t)readHeader(f).nframes;
		}

		bool readCoordinates(const string& filename, const TopolInfo& topol_info, Molecule** molecs, PBCBox& bounds) const override {
			ifstream f(filename, ios::binary);
			if(!f.is_open()) { cout << "Failed to open file " << filename << endl; return false; }
			if(!molecs) return false;

			const Header h= readHeader(f);
			size_t in_molecules= 0;
			for(int m= 0; m < topol_info.num_molecules; m++) in_molecules+= topol_info.atom_type_name_charge_mass[m].size();
			if((int)h.natoms != topol_info.total_number_of_atoms || in_molecules != h.natoms)
				fail(to_string(h.natoms) + " atoms in the trajectory, " + to_string(topol_info.total_number_of_atoms) + " in the topology");
			if(i_frame < 0 || (uint64_t)i_frame >= h.nframes)
				fail("frame " + to_string(i_frame) + " out of range (the file has " + to_string(h.nframes) + ")");

			if(h.cell_lengths.present && h.cell_angles.present)
				bounds= makeBox(readRecord(f, h, h.cell_lengths, i_frame, 3), readRecord(f, h, h.cell_angles, i_frame, 3));
			else bounds= topol_info.default_system_bounds;

			const vector<double> xyz= readRecord(f, h, h.coordinates, i_frame, 3*(size_t)h.natoms);

			size_t atom= 0;
			for(int mol= 0; mol < topol_info.num_molecules; mol++) {
				const auto& atom_data= topol_info.atom_type_name_charge_mass[mol];
				vector<Atom> built;
				built.reserve(atom_data.size());
				for(int j= 0; j < (int)atom_data.size(); j++, atom++) {
					const auto& [type, name, charge, mass]= atom_data.at(j);
					const auto& [epsilon, sigma]= topol_info.type_LJparam.at(type);
					built.emplace_back(Vector((Real)xyz[3*atom], (Real)xyz[3*atom+1], (Real)xyz[3*atom+2]),
					                   (int)atom+1, mass, charge, epsilon, sigma, topol_info.type_Z.at(type), type);
				}
				const int n= (int)built.size();
				const bool water= isWater(built);
				Atom* atoms= new Atom[n];
				std::copy(built.begin(), built.end(), atoms);
				if(water) molecs[mol]= new Water(mol+1, atoms, n);
				else      molecs[mol]= new Molecule(mol+1, atoms, n);
			}
			return true;
		}
};

#endif // AMBER_NETCDF_READERS_HPP
