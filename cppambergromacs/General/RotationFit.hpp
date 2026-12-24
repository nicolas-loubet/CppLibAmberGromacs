#ifndef ROTATIONFIT_HPP
#define ROTATIONFIT_HPP

#include "Vector.hpp"
#include <utility>
#include <vector>

namespace RotationFit {

	/** Eigenvector of the largest eigenvalue of a symmetric 4x4 matrix (cyclic Jacobi). `a` is destroyed. */
	inline void largestEigenvector(double a[4][4], double q[4]) {
		double v[4][4]= {{1,0,0,0},{0,1,0,0},{0,0,1,0},{0,0,0,1}};
		for(int sweep= 0; sweep < 50; sweep++) {
			for(int i= 0; i < 3; i++) for(int j= i+1; j < 4; j++) {
				if(a[i][j] == 0) continue;
				const double theta= 0.5 * (a[j][j] - a[i][i]) / a[i][j];
				const double t= std::copysign(1.0, theta) / (std::fabs(theta) + std::sqrt(theta*theta + 1));
				const double c= 1 / std::sqrt(t*t + 1), s= t*c;
				for(int k= 0; k < 4; k++) { // A J and V J
					const double aki= a[k][i], akj= a[k][j], vki= v[k][i], vkj= v[k][j];
					a[k][i]= c*aki - s*akj; a[k][j]= s*aki + c*akj;
					v[k][i]= c*vki - s*vkj; v[k][j]= s*vki + c*vkj;
				}
				for(int k= 0; k < 4; k++) { // J^T A
					const double aik= a[i][k], ajk= a[j][k];
					a[i][k]= c*aik - s*ajk; a[j][k]= s*aik + c*ajk;
				}
			}
		}
		int best= 0;
		for(int i= 1; i < 4; i++) if(a[i][i] > a[best][best]) best= i;
		for(int k= 0; k < 4; k++) q[k]= v[k][best];
	}

	/**
	 * Proper rotation R that best maps first -> second (Horn's quaternion method).
	 * @return An inactive Rotation if R is the identity
	 * @throws std::runtime_error if there is no data or the RMSD of the fit exceeds max_rmsd (A)
	 */
	inline Rotation fit(const std::vector<std::pair<Vector,Vector>>& pairs, double max_rmsd= 0.01) {
		if(pairs.empty()) throw std::runtime_error("RotationFit: there are no intramolecular vectors to compare");
		double s[3][3]= {};
		for(const auto& p: pairs) {
			const double a[3]= {p.first.x, p.first.y, p.first.z}, b[3]= {p.second.x, p.second.y, p.second.z};
			for(int i= 0; i < 3; i++) for(int j= 0; j < 3; j++) s[i][j]+= a[i]*b[j];
		}
		double n[4][4]= {
			{s[0][0]+s[1][1]+s[2][2], s[1][2]-s[2][1],          s[2][0]-s[0][2],          s[0][1]-s[1][0]},
			{s[1][2]-s[2][1],         s[0][0]-s[1][1]-s[2][2],  s[0][1]+s[1][0],          s[2][0]+s[0][2]},
			{s[2][0]-s[0][2],         s[0][1]+s[1][0],         -s[0][0]+s[1][1]-s[2][2],  s[1][2]+s[2][1]},
			{s[0][1]-s[1][0],         s[2][0]+s[0][2],          s[1][2]+s[2][1],         -s[0][0]-s[1][1]+s[2][2]}};
		double q[4];
		largestEigenvector(n, q);
		const double w= q[0], x= q[1], y= q[2], z= q[3];
		const Vector cx(1-2*(y*y+z*z), 2*(x*y+w*z),   2*(x*z-w*y));
		const Vector cy(2*(x*y-w*z),   1-2*(x*x+z*z), 2*(y*z+w*x));
		const Vector cz(2*(x*z+w*y),   2*(y*z-w*x),   1-2*(x*x+y*y));
		Rotation r(cx, cy, cz);

		double sum= 0;
		for(const auto& p: pairs) {
			const Vector d= p.second - r.toLabFrame(p.first);
			sum+= d.dot(d);
		}
		const double rmsd= std::sqrt(sum / pairs.size());
		if(!(rmsd <= max_rmsd))
			throw std::runtime_error("RotationFit: not a rigid rotation of the reference (RMSD " + std::to_string(rmsd) + " A)");

		const Rotation identity;
		for(int i= 0; i < 9; i++) if(std::fabs(r.m[i] - identity.m[i]) > 1e-5) return r;
		return identity;
	}
}

#endif // ROTATIONFIT_HPP
