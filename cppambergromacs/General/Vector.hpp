#ifndef VECTOR_HPP
#define VECTOR_HPP

/**
 * Version: April 2025
 * Author: Nicolás Loubet
 */

#include <ostream>
#include <cmath>
#include <string>
#include <algorithm>
#include <stdexcept>

#if defined(USE_TRUNCATED_OCTAHEDRON) && !defined(USE_TRICLINIC_PBC)
#define USE_TRICLINIC_PBC
#endif

/** Forces inlining of the PBC kernel (it is called from the three PBC functions, in hot loops) */
#if defined(_MSC_VER)
	#define PBC_FORCE_INLINE __forceinline
#elif defined(__GNUC__) || defined(__clang__)
	#define PBC_FORCE_INLINE inline __attribute__((always_inline))
#else
	#define PBC_FORCE_INLINE inline
#endif

/**
 * This class creates a mathematical Vector, with components x, y and z (3D system)
 */
class Vector {
	public:
		static constexpr double PI = 3.14159265358979323846;
		static constexpr Real EPSILON= 1e-5;
		static constexpr Real RAD2DEG= 180.0 / static_cast<Real>(PI);
	
		Real x, y, z;

		/**
		 * Basic constructor
		 * @param v_x Is the x component of the vector (default=0)
		 * @param v_y Is the y component of the vector (default=0)
		 * @param v_z Is the z component of the vector (default=0)
		 */
		Vector(Real v_x= 0.0, Real v_y= 0.0, Real v_z= 0.0): x(v_x), y(v_y), z(v_z) {}

		/**
		 * Constructor for assigment
		 * @param v Other vector already defined
		 */
		Vector(const Vector& v): x(v.x), y(v.y), z(v.z) {}

		/**
		 * Compute the module of the vector
		 * @return module of the vector
		 */
		Real magnitude() const {
			return sqrt(x*x+y*y+z*z);
		}

		/**
		 * To compare two vectors in magnitude. Otherwise, use ==
		 * @param v Other vector to compare
		 * @return true if both vectors have the same magnitude (tolerance of e-5)
		 */
		bool hasEqualMagnitude(const Vector& v) const {
			return std::fabs(magnitude() - v.magnitude()) < EPSILON;
		}

		/**
		 * OVERLOAD of operator + for two vectors
		 * @param v Other vector to sum
		 * @return The sum of each component in a new Vector object
		 */
		Vector operator +(const Vector& v) const {
			return Vector(x+v.x, y+v.y, z+v.z);
		}

		/**
		 * OVERLOAD of operator - for two vectors
		 * @param v Other vector to substract
		 * @return The substraction of each component in a new Vector object
		 */
		Vector operator -(const Vector& v) const {
			return Vector(x-v.x, y-v.y, z-v.z);
		}

		/**
		 * OVERLOAD of operator * for two vectors
		 * @param v Other vector to operate
		 * @return The scalar product of both vectors
		 */
		Real operator *(const Vector& v) const {
			return x*v.x + y*v.y + z*v.z;
		}

		/**
		 * OVERLOAD of operator * for one vector and a scalar
		 * @param k A constant (scalar)
		 * @return The product of each component with the scalar k in a new Vector object
		 */
		Vector operator *(const Real k) const {
			return Vector(x*k, y*k, z*k);
		}

		/**
		 * OVERLOAD of operator / for one vector and a scalar
		 * @param k A constant (scalar)
		 * @return The division of each component with the scalar k in a new Vector object
		 */
		Vector operator /(const Real k) const {
			return Vector(x/k, y/k, z/k);
		}


		/**
		 * OVERLOAD of operator % for two vectors
		 * @param v Other vector to operate
		 * @return The cross (vector) product of both vectors, a new Vector object
		 */
		Vector operator %(const Vector& v) const {
			return Vector(y*v.z-z*v.y, z*v.x-x*v.z, x*v.y-y*v.x);
		}

		/**
		 * Dot product for two vectors (this one and the parameter)
		 * @param v Other vector to operate
		 * @return The scalar product of both vectors
		 */
		Real dot(const Vector& v) const {
			return x*v.x + y*v.y + z*v.z;
		}

		/**
		 * Cross product for two vectors (this one and the parameter)
		 * @param v Other vector to operate
		 * @return The cross (vector) product of both vectors, a new Vector object
		 */
		Vector cross(const Vector& v) const {
			return Vector(y*v.z-z*v.y, z*v.x-x*v.z, x*v.y-y*v.x);
		}

		/**
		 * Normalize the vector (unit vector)
		 * @return The normalized vector in a new Vector object
		 */
		void normalize() {
			Real m= magnitude();
			if(m > EPSILON) {
				x/= m;
				y/= m;
				z/= m;
			}
		}

		/**
		 * Normalize the vector (unit vector)
		 * @return The normalized vector in a new Vector object
		 */
		Vector getNormalized() const {
			Real m= magnitude();
			if(m > EPSILON) return Vector(x/m, y/m, z/m);
			return Vector();
		}

		/**
		 * Compute the volume of the parallelepiped formed by the three vectors
		 * @return The volume of the parallelepiped
		 */
		Real volumeBox() const {
			return x*y*z;
		}

		/**
		 * OVERLOAD of operator += for two vectors
		 * @param v Other vector to operate
		 * @return The sum of each component, replacing the actual object
		 */
		Vector& operator+=(const Vector& v) {
			x+= v.x; y+= v.y; z+= v.z;
			return *this;
		}

		/**
		 * OVERLOAD of operator -= for two vectors
		 * @param v Other vector to operate
		 * @return The substraction of each component, replacing the actual object
		 */
		Vector& operator-=(const Vector& v) {
			x-= v.x; y-= v.y; z-= v.z;
			return *this;
		}

		/**
		 * OVERLOAD of operator *= for a vector (this) and a scalar
		 * @param k A constant (scalar)
		 * @return The product of each component with the scalar k, replacing the actual object
		 */
		Vector& operator*=(const Real k) {
			x*= k; y*= k; z*= k;
			return *this;
		}

		/**
		 * OVERLOAD of operator /= for a vector (this) and a scalar
		 * @param v Other vector to operate
		 * @return The division of each component with the scalar k, replacing the actual object
		 */
		Vector& operator/=(const Real k) {
			x/= k; y/= k; z/= k;
			return *this;
		}

		/**
		 * OVERLOAD of operator %= for two vectors
		 * @param v Other vector to operate
		 * @return The cross (vector) product of both vectors, replacing the actual object
		 */
		Vector& operator%=(const Vector& v) {
			Real new_x= y*v.z - z*v.y;
			Real new_y= z*v.x - x*v.z;
			Real new_z= x*v.y - y*v.x;
			x= new_x; y= new_y; z= new_z;
			return *this;
		}

		/**
		 * OVERLOAD of operator == for two vectors
		 * To compare two vectors in component. For comparing magnitud use equalsMagnitud()
		 * @param v Other vector to compare
		 * @return true if both vectors have the same components in x, y, and z (tolerance of e-5)
		 */
		bool operator ==(const Vector& v) const {
			return std::fabs(x - v.x) < EPSILON && std::fabs(y - v.y) < EPSILON && std::fabs(z - v.z) < EPSILON;
		}

		/**
		 * OVERLOAD of operator != for two vectors
		 * To compare two vectors in component. For comparing magnitud use !hasEqualsMagnitud()
		 * @param v Other vector to compare
		 * @return true if both vectors DO NOT have the same components in x, y, and z
		 */
		bool operator !=(const Vector& v) const {
			return !(*this==v);
		}

		/**
		 * OVERLOAD of operator < for two vectors
		 * To compare two vectors in magnitud
		 * @param v Other vector to compare
		 * @return true if this vector has a minor magnitud than v
		 */
		bool operator <(const Vector& v) const {
			return magnitude()<v.magnitude();
		}

		/**
		 * OVERLOAD of operator > for two vectors
		 * To compare two vectors in magnitud
		 * @param v Other vector to compare
		 * @return true if this vector has a major magnitud than v
		 */
		bool operator >(const Vector& v) const {
			return magnitude()>v.magnitude();
		}

		/**
		 * OVERLOAD of operator <= for two vectors
		 * To compare two vectors in magnitud
		 * @param v Other vector to compare
		 * @return true if this vector has a minor or equal magnitud than v
		 */
		bool operator <=(const Vector& v) const {
			return magnitude()<=v.magnitude();
		}

		/**
		 * OVERLOAD of operator >= for two vectors
		 * To compare two vectors in magnitud
		 * @param v Other vector to compare
		 * @return true if this vector has a major or equal magnitud than v
		 */
		bool operator >=(const Vector& v) const {
			return magnitude()>=v.magnitude();
		}

		/**
		 * Rotate this vector around a given axis by a given angle (Rodrigues' rotation formula)
		 * @param axis Unit vector representing the axis of rotation
		 * @param angle Angle of rotation in radians
		 * @return Rotated vector
		 */
		Vector rotatedAround(const Vector& axis, Real angle) const {
			if(angle==0.0) return *this;
			if(axis.magnitude()==0.0) return *this;
			Vector k= axis;
			k.normalize();
			Real cos_theta= std::cos(angle);
			Real sin_theta= std::sin(angle);
			return (*this)*cos_theta + (k%(*this))*sin_theta + k*(k*(*this)) * (1-cos_theta);
		}

		/**
		 * Print a VMD-like representation of the vector
		 * @return A string representation of the vector in the format: {x y z}
		 */
		std::string toVMD() const {
			return "{" + std::to_string(x) + " " + std::to_string(y) + " " + std::to_string(z) + "}";
		}

		/**
		 * Mixed product (triple scalar product) between three vectors
		 * @param a First vector
		 * @param b Second vector
		 * @param c Third vector
		 * @return The scalar value of the mixed product, volume of the parallelepiped formed by the three vectors
		 */
		static Real mixedProduct(const Vector& a, const Vector& b, const Vector& c) {
			return a.dot(b % c);
		}

};

/**
 * Scalar multiplication from left side. Same as operator* but with the scalar in the left side
 * @param k A constant (scalar)
 * @param v Vector to operate
 * @return The product of each component with the scalar k in a new Vector object
 */
inline Vector operator*(Real k, const Vector& v) {
	return v * k;
}

/**
 * OVERLOAD of operator << for a Vector
 * Writes the components of the vector in the format: {x y z}
 * @param o Ostream to write in
 * @param v Vector to write
 * @return Ostream with the writed string
 */
inline std::ostream& operator <<(std::ostream& o, const Vector& v) {
	o << "{" << v.x << " " << v.y << " " << v.z << "}";
	return o;
}

/**
 * Rigid rotation of the coordinates with respect to the axes of the periodic box: lab = R * box.
 * Inactive (identity) by default.
 */
struct Rotation {
	Real m[9];   // row-major R
	bool active;

	Rotation(): m{1,0,0, 0,1,0, 0,0,1}, active(false) {}

	/** From the images of the x, y and z axes (columns of R), which must be orthonormal */
	Rotation(const Vector& cx, const Vector& cy, const Vector& cz): m{cx.x,cy.x,cz.x, cx.y,cy.y,cz.y, cx.z,cy.z,cz.z}, active(true) {}

	/** R^T * (x,y,z), in place */
	PBC_FORCE_INLINE void toBoxFrame(Real& x, Real& y, Real& z) const {
		const Real a= x, b= y, c= z;
		x= m[0]*a + m[3]*b + m[6]*c; y= m[1]*a + m[4]*b + m[7]*c; z= m[2]*a + m[5]*b + m[8]*c;
	}

	/** R * (x,y,z), in place */
	PBC_FORCE_INLINE void toLabFrame(Real& x, Real& y, Real& z) const {
		const Real a= x, b= y, c= z;
		x= m[0]*a + m[1]*b + m[2]*c; y= m[3]*a + m[4]*b + m[5]*c; z= m[6]*a + m[7]*b + m[8]*c;
	}

	Vector toBoxFrame(Vector v) const { toBoxFrame(v.x, v.y, v.z); return v; }
	Vector toLabFrame(Vector v) const { toLabFrame(v.x, v.y, v.z); return v; }
};

#ifdef USE_TRICLINIC_PBC
/**
 * Periodic box. The box vectors are stored in lower-triangular form (GROMACS/LAMMPS/PDB convention): a=(ax,0,0), b=(bx,by,0), c=(cx,cy,cz).
 * x, y, z keep the lengths |a|, |b|, |c|, so code that only needs the three lengths still works.
 */
struct PBCBox {
	Real x, y, z;                       // |a|, |b|, |c|
	Real ax, bx, by, cx, cy, cz;        // lower-triangular box matrix
	Real iax, iby, icz;                 // reciprocals of the diagonal
	Real r_in2;                         // squared inscribed radius of the Voronoi cell: closer than this => minimum image guaranteed
	int nrel;                           // number of Voronoi-relevant vector pairs (0 for orthorhombic boxes)
	Real vx[7], vy[7], vz[7], vv[7];    // relevant vectors (each stands for +-v) and their squared norms
	Rotation rot;                       // rotation of the coordinates with respect to the box
	bool bco;                           // body-centered orthorhombic lattice (BCC, truncated octahedron, ...)
	Real ux[3], uy[3], uz[3];           // unit vectors of the orthorhombic axes (bco only)
	Real bL[3], biL[3], bhL[3];         // lengths of the orthorhombic cell, reciprocals and halves (bco only)
	Real bq;                            // sum(L_i^2)/4: threshold of the body-center criterion (bco only)

	/** Empty box (no wrapping is applied) */
	PBCBox(): x(0), y(0), z(0), ax(0), bx(0), by(0), cx(0), cy(0), cz(0), iax(0), iby(0), icz(0), r_in2(0), nrel(0), bco(false), bq(0) {
		for(int k= 0; k < 7; k++) vx[k]= vy[k]= vz[k]= vv[k]= 0;
		for(int k= 0; k < 3; k++) ux[k]= uy[k]= uz[k]= bL[k]= biL[k]= bhL[k]= 0;
	}

	/** Orthorhombic box from its three lengths (implicit, so a Vector can be used wherever a PBCBox is expected) */
	PBCBox(const Vector& abc): PBCBox() {
		set(abc.x, 0, abc.y, 0, 0, abc.z);
	}

	/**
	 * Box from lengths and angles in degrees
	 * @throws std::invalid_argument if the parameters do not define a valid box
	 */
	static PBCBox fromAngles(double a, double b, double c, double alpha, double beta, double gamma) {
		const double r= Vector::PI / 180.0;
		const double ca= std::cos(alpha*r), cb= std::cos(beta*r), cg= std::cos(gamma*r), sg= std::sin(gamma*r);
		if(!(a > 0 && b > 0 && c > 0) || std::fabs(sg) < 1e-9) throw std::invalid_argument("PBCBox: invalid lengths or gamma");
		const double cx= c*cb, cy= c*(ca - cb*cg)/sg, cz2= c*c - cx*cx - cy*cy;
		if(!(cz2 > 0)) throw std::invalid_argument("PBCBox: the angles do not define a valid box");
		PBCBox box;
		box.set(a, b*cg, b*sg, cx, cy, std::sqrt(cz2));
		return box;
	}

	/** Box from the lower-triangular matrix: a=(ax,0,0), b=(bx,by,0), c=(cx,cy,cz) (GROMACS .gro, LAMMPS tilts) */
	static PBCBox fromLowerTriangular(double ax, double bx, double by, double cx, double cy, double cz) {
		if(!(ax > 0 && by > 0 && cz > 0)) throw std::invalid_argument("PBCBox: the diagonal must be positive");
		PBCBox box;
		box.set(ax, bx, by, cx, cy, cz);
		return box;
	}

	/** Lengths |a|, |b|, |c| as a Vector */
	operator Vector() const { return Vector(x, y, z); }

	/** @return true if both boxes have the same vectors (rotation aside) */
	bool hasEqualShape(const PBCBox& o) const {
		const Real d[6]= {ax-o.ax, bx-o.bx, by-o.by, cx-o.cx, cy-o.cy, cz-o.cz};
		for(Real v: d) if(std::fabs(v) > static_cast<Real>(0.01)) return false;
		return true;
	}

	/** @return true if the box is orthorhombic */
	bool isOrthorhombic() const { return nrel == 0; }

	/** @return Volume of the box (volume of the unit cell, e.g. 0.77 d^3 for a truncated octahedron) */
	Real volumeBox() const { return ax*by*cz; }

	private:
		void set(double ax_, double bx_, double by_, double cx_, double cy_, double cz_) {
			if(!(ax_ > 0 && by_ > 0 && cz_ > 0)) { *this= PBCBox(); return; }
			ax= ax_; bx= bx_; by= by_; cx= cx_; cy= cy_; cz= cz_;
			iax= 1/ax_; iby= 1/by_; icz= 1/cz_;
			x= ax_; y= std::sqrt(bx_*bx_ + by_*by_); z= std::sqrt(cx_*cx_ + cy_*cy_ + cz_*cz_);
			nrel= 0;
			r_in2= 0.25 * std::min(ax_*ax_, std::min(by_*by_, cz_*cz_));
			const double tol= 1e-6 * ax_;
			if(std::fabs(bx_) < tol && std::fabs(cx_) < tol && std::fabs(cy_) < tol) return;

			// Selling reduction: obtuse superbase b[0..3] (sum zero). Its Voronoi-relevant vectors are
			// +-b[i] and +-(b[0]+b[j]) (7 pairs), a superset of the faces of the Voronoi cell (3D lattices).
			double b[4][3]= {{-(ax_+bx_+cx_), -(by_+cy_), -cz_}, {ax_,0,0}, {bx_,by_,0}, {cx_,cy_,cz_}};
			const double eps= 1e-6 * ax_ * ax_;
			for(int it= 0; it < 200; it++) {
				bool changed= false;
				for(int i= 0; i < 4 && !changed; i++) for(int j= i+1; j < 4 && !changed; j++) {
					if(b[i][0]*b[j][0] + b[i][1]*b[j][1] + b[i][2]*b[j][2] > eps) {
						int k= -1, l= -1;
						for(int m= 0; m < 4; m++) if(m != i && m != j) { if(k < 0) k= m; else l= m; }
						for(int d= 0; d < 3; d++) { b[k][d]+= b[i][d]; b[l][d]+= b[i][d]; b[i][d]= -b[i][d]; }
						changed= true;
					}
				}
				if(!changed) break;
			}
			double min_vv= 1e300;
			for(int n= 0; n < 7; n++) {
				double v[3];
				for(int d= 0; d < 3; d++) v[d]= (n < 4) ? b[n][d] : b[0][d] + b[n-3][d];
				vx[n]= v[0]; vy[n]= v[1]; vz[n]= v[2];
				vv[n]= v[0]*v[0] + v[1]*v[1] + v[2]*v[2];
				min_vv= std::min(min_vv, (double)vv[n]);
			}
			nrel= 7;
			r_in2= 0.25 * min_vv;

			// Body-centered orthorhombic lattice (BCC, truncated octahedron, rhombic dodecahedron, ...)?
			// It is L = O U (O + h), with O generated by three mutually orthogonal lattice vectors u_i and h=(u1+u2+u3)/2 in L.
			// Search u_i among the lattice vectors n1*b1 + n2*b2 + n3*b3 (|n_i| <= 2) of the reduced superbase.
			struct Cand { int n[3]; double w[3]; double len2; };
			Cand cand[62]; int nc= 0;
			for(int n1= -2; n1 <= 2; n1++) for(int n2= -2; n2 <= 2; n2++) for(int n3= -2; n3 <= 2; n3++) {
				if(!(n1 > 0 || (n1 == 0 && n2 > 0) || (n1 == 0 && n2 == 0 && n3 > 0))) continue; // one of each +-pair
				Cand& c= cand[nc++];
				c.n[0]= n1; c.n[1]= n2; c.n[2]= n3; c.len2= 0;
				for(int d= 0; d < 3; d++) { c.w[d]= n1*b[1][d] + n2*b[2][d] + n3*b[3][d]; c.len2+= c.w[d]*c.w[d]; }
			}
			auto orth= [&cand](int i, int j) { return std::fabs(cand[i].w[0]*cand[j].w[0] + cand[i].w[1]*cand[j].w[1] + cand[i].w[2]*cand[j].w[2]) <= 1e-6 * std::sqrt(cand[i].len2 * cand[j].len2); };
			int best[3]= {-1, -1, -1}; double best_len2= 1e300;
			for(int i= 0; i < nc; i++) for(int j= i+1; j < nc; j++) {
				if(!orth(i, j)) continue;
				for(int k= j+1; k < nc; k++) {
					if(!orth(i, k) || !orth(j, k)) continue;
					const int* A= cand[i].n; const int* B= cand[j].n; const int* C= cand[k].n;
					const int det= A[0]*(B[1]*C[2] - B[2]*C[1]) - A[1]*(B[0]*C[2] - B[2]*C[0]) + A[2]*(B[0]*C[1] - B[1]*C[0]);
					if(det != 2 && det != -2) continue;
					if((A[0]+B[0]+C[0]) % 2 || (A[1]+B[1]+C[1]) % 2 || (A[2]+B[2]+C[2]) % 2) continue;
					const double l2= cand[i].len2 + cand[j].len2 + cand[k].len2;
					if(l2 < best_len2) { best_len2= l2; best[0]= i; best[1]= j; best[2]= k; }
				}
			}
			if(best[0] >= 0) {
				double P[3][3], len[3], e[3][3];
				for(int k= 0; k < 3; k++) { len[k]= std::sqrt(cand[best[k]].len2); for(int d= 0; d < 3; d++) P[k][d]= cand[best[k]].w[d]; }
				for(int d= 0; d < 3; d++) e[0][d]= P[0][d] / len[0];
				double dot= P[1][0]*e[0][0] + P[1][1]*e[0][1] + P[1][2]*e[0][2], n1= 0; // Gram-Schmidt: orthonormal to machine precision
				for(int d= 0; d < 3; d++) { e[1][d]= P[1][d] - dot*e[0][d]; n1+= e[1][d]*e[1][d]; }
				n1= std::sqrt(n1); for(int d= 0; d < 3; d++) e[1][d]/= n1;
				e[2][0]= e[0][1]*e[1][2] - e[0][2]*e[1][1]; e[2][1]= e[0][2]*e[1][0] - e[0][0]*e[1][2]; e[2][2]= e[0][0]*e[1][1] - e[0][1]*e[1][0];
				double sum2= 0;
				for(int k= 0; k < 3; k++) { ux[k]= e[k][0]; uy[k]= e[k][1]; uz[k]= e[k][2]; bL[k]= len[k]; biL[k]= 1.0/len[k]; bhL[k]= 0.5*len[k]; sum2+= len[k]*len[k]; }
				bq= 0.25 * sum2;
				bco= true;
			}
		}
};
#else
/** Without USE_TRICLINIC_PBC the periodic box is orthorhombic: its three lengths, plus the rotation of the coordinates */
struct PBCBox : public Vector {
	Rotation rot;

	PBCBox(Real a= 0, Real b= 0, Real c= 0): Vector(a, b, c) {}
	PBCBox(const Vector& abc): Vector(abc) {}

	/** @return true if both boxes have the same lengths (rotation aside) */
	bool hasEqualShape(const PBCBox& o) const {
		return std::fabs(x-o.x) <= 0.01 && std::fabs(y-o.y) <= 0.01 && std::fabs(z-o.z) <= 0.01;
	}
};
#endif

namespace detail {
#ifdef USE_TRICLINIC_PBC
	/**
	 * Minimum image of the displacement (dx,dy,dz) for a triclinic box. Body-centered orthorhombic lattices go through bcoResidual.
	 * 1) triangular reduction to the centered parallelepiped (z, then y, then x)
	 * 2) fast exit if the point is inside the inscribed sphere of the Voronoi cell
	 * 3) otherwise descent with the Voronoi-relevant vectors until the point is inside the cell
	 */
	
	/** Body-centered orthorhombic lattices: residual (r0,r1,r2) of the minimum image in the frame of the orthorhombic axes. */
	PBC_FORCE_INLINE void bcoResidual(Real dx, Real dy, Real dz, const PBCBox& box, Real& r0, Real& r1, Real& r2) {
		const Real half= static_cast<Real>(0.5);
		const Real s0= dx*box.ux[0] + dy*box.uy[0] + dz*box.uz[0];
		const Real s1= dx*box.ux[1] + dy*box.uy[1] + dz*box.uz[1];
		const Real s2= dx*box.ux[2] + dy*box.uy[2] + dz*box.uz[2];
		r0= s0 - box.bL[0]*std::floor(s0*box.biL[0] + half);
		r1= s1 - box.bL[1]*std::floor(s1*box.biL[1] + half);
		r2= s2 - box.bL[2]*std::floor(s2*box.biL[2] + half);
		// the body center (+-L/2 in every axis) is closer iff sum(L_i |r_i|) > sum(L_i^2)/4
		const Real m= (box.bL[0]*std::fabs(r0) + box.bL[1]*std::fabs(r1) + box.bL[2]*std::fabs(r2) > box.bq) ? static_cast<Real>(1) : static_cast<Real>(0);
		r0-= m*std::copysign(box.bhL[0], r0); r1-= m*std::copysign(box.bhL[1], r1); r2-= m*std::copysign(box.bhL[2], r2);
	}

	PBC_FORCE_INLINE void wrapAligned(Real& dx, Real& dy, Real& dz, const PBCBox& box) {
		if(box.bco) {
			Real r0, r1, r2;
			bcoResidual(dx, dy, dz, box, r0, r1, r2);
			dx= r0*box.ux[0] + r1*box.ux[1] + r2*box.ux[2];
			dy= r0*box.uy[0] + r1*box.uy[1] + r2*box.uy[2];
			dz= r0*box.uz[0] + r1*box.uz[1] + r2*box.uz[2];
			return;
		}
		Real n= std::floor(dz*box.icz + static_cast<Real>(0.5));
		dz-= n*box.cz; dy-= n*box.cy; dx-= n*box.cx;
		n= std::floor(dy*box.iby + static_cast<Real>(0.5));
		dy-= n*box.by; dx-= n*box.bx;
		n= std::floor(dx*box.iax + static_cast<Real>(0.5));
		dx-= n*box.ax;
		if(box.nrel == 0) return;
		if(dx*dx + dy*dy + dz*dz <= box.r_in2) return;
		for(int pass= 0; pass < 16; pass++) {
			bool changed= false;
			for(int k= 0; k < box.nrel; k++) {
				const Real p= dx*box.vx[k] + dy*box.vy[k] + dz*box.vz[k];
				if(static_cast<Real>(2)*std::fabs(p) > box.vv[k]) {
					const Real sgn= (p > 0) ? static_cast<Real>(1) : static_cast<Real>(-1);
					dx-= sgn*box.vx[k]; dy-= sgn*box.vy[k]; dz-= sgn*box.vz[k];
					changed= true;
				}
			}
			if(!changed) break;
		}
	}

	/** Squared norm of the minimum image of (dx,dy,dz): for body-centered orthorhombic lattices it is computed in the rotated frame, without rotating back */
	PBC_FORCE_INLINE Real alignedNorm2(Real dx, Real dy, Real dz, const PBCBox& box) {
		if(box.bco) {
			Real r0, r1, r2;
			bcoResidual(dx, dy, dz, box, r0, r1, r2);
			return r0*r0 + r1*r1 + r2*r2;
		}
		wrapAligned(dx, dy, dz, box);
		return dx*dx + dy*dy + dz*dz;
	}
#else
	/** Minimum image of the displacement (dx,dy,dz) for an orthorhombic box */
	PBC_FORCE_INLINE void wrapAligned(Real& dx, Real& dy, Real& dz, const PBCBox& box) {
		dx-= box.x * std::floor(dx / box.x + static_cast<Real>(0.5));
		dy-= box.y * std::floor(dy / box.y + static_cast<Real>(0.5));
		dz-= box.z * std::floor(dz / box.z + static_cast<Real>(0.5));
	}
	PBC_FORCE_INLINE Real alignedNorm2(Real dx, Real dy, Real dz, const PBCBox& box) {
		wrapAligned(dx, dy, dz, box);
		return dx*dx + dy*dy + dz*dz;
	}
#endif

	/** Minimum image of a displacement given in the frame of the coordinates */
	PBC_FORCE_INLINE void wrapPBC(Real& dx, Real& dy, Real& dz, const PBCBox& box) {
		if(!box.rot.active) { wrapAligned(dx, dy, dz, box); return; }
		box.rot.toBoxFrame(dx, dy, dz);
		wrapAligned(dx, dy, dz, box);
		box.rot.toLabFrame(dx, dy, dz);
	}
	/** Squared norm of the minimum image: the norm does not change, so there is no need to rotate back */
	PBC_FORCE_INLINE Real wrappedNorm2(Real dx, Real dy, Real dz, const PBCBox& box) {
		if(box.rot.active) box.rot.toBoxFrame(dx, dy, dz);
		return alignedNorm2(dx, dy, dz, box);
	}
}

/**
 * Compute the distance between two vectors without using Periodic Boundary Conditions (PBC)
 * @param a First vector (position)
 * @param b Second vector (position)
 * @return The scalar distance between the two points
 */
inline Real distanceWithoutPBC(const Vector& a, const Vector& b) {
	Real dx= a.x - b.x;
	Real dy= a.y - b.y;
	Real dz= a.z - b.z;
	return std::sqrt(dx*dx + dy*dy + dz*dz);
}

/**
 * Compute the squared minimum image distance between two positions under PBC
 * @param a First position vector
 * @param b Second position vector
 * @param box Periodic box (orthorhombic Vector, or triclinic PBCBox with USE_TRICLINIC_PBC)
 * @return Squared minimum image distance
 */
inline Real squaredDistancePBC(const Vector& a, const Vector& b, const PBCBox& box) {
	Real dx= a.x - b.x;
	Real dy= a.y - b.y;
	Real dz= a.z - b.z;
	return detail::wrappedNorm2(dx, dy, dz, box);
}

/**
 * Compute the minimum-image distance between two vectors using Periodic Boundary Conditions (PBC)
 * @param a First vector (position)
 * @param b Second vector (position)
 * @param box Periodic box (orthorhombic Vector, or triclinic PBCBox with USE_TRICLINIC_PBC)
 * @return The scalar distance between the two points using minimum image convention
 */
inline Real distancePBC(const Vector& a, const Vector& b, const PBCBox& box) {
	return std::sqrt(squaredDistancePBC(a, b, box));
}

/**
 * Compute the minimum image displacement vector between two positions under PBC
 * @param a First position vector
 * @param b Second position vector
 * @param box Periodic box (orthorhombic Vector, or triclinic PBCBox with USE_TRICLINIC_PBC)
 * @return Minimum image displacement vector from b to a
 */
inline Vector displacementPBC(const Vector& a, const Vector& b, const PBCBox& box) {
	Real dx= a.x - b.x;
	Real dy= a.y - b.y;
	Real dz= a.z - b.z;
	detail::wrapPBC(dx, dy, dz, box);
	return Vector(dx, dy, dz);
}

/**
 * Compute the 2D distance between two vectors without using PBC
 * @param a First vector (position)
 * @param b Second vector (position)
 * @return The scalar distance between the two points, in 2D (ignoring z component)
 */
inline Real distance2D(const Vector& a, const Vector& b) {
	Real dx= a.x - b.x;
	Real dy= a.y - b.y;
	return std::sqrt(dx*dx + dy*dy);
}

/**
 * Compute the angle (in radians) between two vectors
 * @param a First vector
 * @param b Second vector
 * @return Angle between a and b in radians (0 <= angle <= PI)
 */
inline Real angleBetweenRadians(const Vector& a, const Vector& b) {
	Real dotProduct= a*b;
	Real magA= a.magnitude();
	Real magB= b.magnitude();
	
	if(magA < Vector::EPSILON || magB < Vector::EPSILON) return 0.0;

	Real cosTheta= dotProduct / (magA * magB);

	// Clamp value to [-1, 1] to avoid NaNs due to floating point errors
	cosTheta= std::max(static_cast<Real>(-1.0), std::min(static_cast<Real>(1.0), cosTheta));

	return std::acos(cosTheta);
}

/**
 * Compute the angle (in degrees) between two vectors
 * @param a First vector
 * @param b Second vector
 * @return Angle between a and b in degrees (0 <= angle <= 180)
 */
inline Real angleBetweenDegrees(const Vector& a, const Vector& b) {
	return angleBetweenRadians(a,b) * Vector::RAD2DEG;
}

/**
 * Calculates the angle that 3 points form in a 3D system
 * @param c1 One of the point in the edges
 * @param c2 The center point
 * @param c3 The other point in an edge
 * @param bounds The coordinate of the last point, so the components are the width, height and length
 * @return The angle in radians formed by the 3 points
 */
inline Real getAngle(Vector c1, Vector c2, Vector c3, const PBCBox& bounds) {
	Real a= distancePBC(c1,c3,bounds); //Opposite to the angle
	Real b= distancePBC(c1,c2,bounds);
	Real c= distancePBC(c2,c3,bounds);
	//Law of cosines
	Real cos_angle= (pow(b,2)+pow(c,2)-pow(a,2))/(2*b*c);
	cos_angle= std::max(static_cast<Real>(-1.0), std::min(static_cast<Real>(1.0), cos_angle)); // Clamp value to [-1, 1] to avoid NaNs due to floating point errors
	return std::fabs(acos(cos_angle));
}

/**
 * Print a VMD-like representation of the line between two points
 * @param a Origin point
 * @param b Destination point
 * @return A string representation of the line in the format: draw line {x1 y1 z1} {x2 y2 z2}
 */
inline std::string lineVMD(const Vector& a, const Vector& b) {
	return "draw line " + a.toVMD() + " " + b.toVMD();
}

#endif // VECTOR_HPP
