#include "BVH.h"
#include <algorithm>

AABB AABB::triangleAABB(const Eigen::Vector3d& A, const Eigen::Vector3d& B, const Eigen::Vector3d& C)
{
	AABB box;

	box.min.x() = std::min({ A.x(), B.x(), C.x() });
	box.min.y() = std::min({ A.y(), B.y(), C.y() });
	box.min.z() = std::min({ A.z(), B.z(), C.z() });

	box.max.x() = std::max({ A.x(), B.x(), C.x() });
	box.max.y() = std::max({ A.y(), B.y(), C.y() });
	box.max.z() = std::max({ A.z(), B.z(), C.z() });

	return box;

}

AABB AABB::merge(const AABB& a, const AABB& b)
{
	AABB result;

	result.min.x() = std::min(a.min.x(), b.min.x());
	result.min.y() = std::min(a.min.y(), b.min.y());
	result.min.z() = std::min(a.min.z(), b.min.z());

	result.max.x() = std::max(a.max.x(), b.max.x());
	result.max.y() = std::max(a.max.y(), b.max.y());
	result.max.z() = std::max(a.max.z(), b.max.z());

	return result;
}

AABB BVH::triBoundingBox(int triId)
{
	const auto& tri = tris_[triId];

	const auto& A = vertices_[tri[0]];
	const auto& B = vertices_[tri[1]];
	const auto& C = vertices_[tri[2]];

	return AABB::triangleAABB(A, B, C);
}

AABB BVH::mergeTriangles(int triIdA, int triIdB)
{
	AABB boxA = triBoundingBox(triIdA);
	AABB boxB = triBoundingBox(triIdB);

	return AABB::merge(boxA, boxB);
}

double BVH::surfaceArea(const AABB& box)
{
	Eigen::Vector3d extent = box.max - box.min;
	double area = 2 * (
		extent.x() * extent.y() +
		extent.x() * extent.z() +
		extent.y() * extent.z()
		);
	return area;
}

bool BVH::intersectAABB(const AABB& box, const Eigen::Vector3d& origin, const Eigen::Vector3d& dir)
{
	double tx1 = (box.min.x() - origin.x()) / dir.x();
	double tx2 = (box.max.x() - origin.x()) / dir.x();

	if (tx1 > tx2)
		std::swap(tx1, tx2);

	double ty1 = (box.min.y() - origin.y()) / dir.y();
	double ty2 = (box.max.y() - origin.y()) / dir.y();

	if (ty1 > ty2)
		std::swap(ty1, ty2);

	double tz1 = (box.min.z() - origin.z()) / dir.z();
	double tz2 = (box.max.z() - origin.z()) / dir.z();

	if (tz1 > tz2)
		std::swap(tz1, tz2);

	// overlap test
	double tEnter = std::max({ tx1, ty1, tz1 });
	double tExit = std::min({ tx2, ty2, tz2 });

	if (tEnter > tExit) return false;
	if (tExit < 0) return false;

	return true;
}

bool BVH::intersectTriangle(int triId, const Eigen::Vector3d& origin, const Eigen::Vector3d& dir, double& t)
{
	const auto& tri = tris_[triId];

	const Eigen::Vector3d& A = vertices_[tri[0]];
	const Eigen::Vector3d& B = vertices_[tri[1]];
	const Eigen::Vector3d& C = vertices_[tri[2]];

	Eigen::Vector3d E1 = B - A;
	Eigen::Vector3d E2 = C - A;

	Eigen::Vector3d P = dir.cross(E2);
	double det = E1.dot(P);

	const double EPS = 1e-8;

	if (std::abs(det) < EPS)
		return false;

	double invDet = 1.0 / det;

	Eigen::Vector3d T = origin - A;

	double u = T.dot(P) * invDet;
	if (u < 0.0 || u > 1.0)
		return false;

	Eigen::Vector3d Q = T.cross(E1);

	double v = dir.dot(Q) * invDet;
	if (v < 0.0 || u + v > 1.0)
		return false;

	t = E2.dot(Q) * invDet;

	if (t < EPS)
		return false;

	return true;
/*
* o + td = 1-u-v V0 + uV1 + vV2

V0 - uV0 - vV0 + uV1 + vV2

V0 + u(V1-V0) + v(V2-V0)

o - V0 + td = ue1 + ve2
s + td = ue1+ ve2

-td + ue1 + ve2 = s


[-d, e1, e2] [t, u, v] = s

-d . cross(e1, e2)
e1 . cross(e2, -d)
e1. cross(d, e2) =  ------> det p


s . cross(e1, e2)

e1. cross(e2, s) 
e2 . cross(s, e1)    -----> t   q


-d. cross(s, e2)
s . cross(e2, -d)
s. cross(d, e2)       --> u    p


-d. cross(e1, s)

d . cross(s, e1) ----> v      q
 this is the full derivation of the moller trumpore algortihm 
	*/
}

Eigen::Vector3d BVH::closestPointOnTriangle(const Eigen::Vector3d& Q, const Eigen::Vector3d& A, const Eigen::Vector3d& B, const Eigen::Vector3d& C)
{
	auto closestPointOnSegment = [](const Eigen::Vector3d& Q,
		const Eigen::Vector3d& X,
		const Eigen::Vector3d& Y)
		{
			Eigen::Vector3d XY = Y - X;  // we will call this function for the three edge sso xy represent a specific edge on the triangle
			double t = XY.dot(Q - X) / XY.squaredNorm(); 
			t = std::max(0.0, std::min(1.0, t)); //clamping operation , which makes t between 0 and 1
			return X + t * XY; // this gives us the actual projected point
		};

	
	const Eigen::Vector3d AB = B - A; // first edge E1
	const Eigen::Vector3d AC = C - A; // second edge E2
	const Eigen::Vector3d N = AB.cross(AC); // normal vector which is a perpendcular vector to both edges
	const double nLen2 = N.squaredNorm();

	/*degenerate triangle case (when the triangle is actually a line)*/
	if (nLen2 < 1e-12)  // if its less than zero
	{
		Eigen::Vector3d P1 = closestPointOnSegment(Q, A, B);
		Eigen::Vector3d P2 = closestPointOnSegment(Q, B, C);
		Eigen::Vector3d P3 = closestPointOnSegment(Q, C, A);
		// as i said we called closestPointOnSegment for each edge which gives us 3 projected points P1 , P2 and P3
		double d1 = (Q - P1).squaredNorm();
		double d2 = (Q - P2).squaredNorm();
		double d3 = (Q - P3).squaredNorm();
		if (d1 < d2 && d1 < d3) return P1;
		if (d2 < d3)             return P2;
		return P3;
		// we calculated the 3 distances between the query point and the projected point for each edge and then we returned the smallest one

	}

	// ---------------------------
	// 2. Project Q onto triangle plane
	// ---------------------------
	Eigen::Vector3d n = N.normalized(); // unit vector that has length 1
	double  dist = (Q - A).dot(n); /* we choose A which is a vertex of the trinagle so its on the plane of the triangle and then we draw a vector
	  between the query point and A and then project that vector into the unit vector which gives us the perpendcular distance between the 
	  query point and the plane the triangle lies in*/
	Eigen::Vector3d P = Q - dist * n;   // projected point

	// ---------------------------
	// 3. Check if inside triangle (barycentric test)
	// ---------------------------
	Eigen::Vector3d v0 = B - A;
	Eigen::Vector3d v1 = C - A;
	Eigen::Vector3d v2 = P - A;

	double d00 = v0.dot(v0);
	double d01 = v0.dot(v1);
	double d11 = v1.dot(v1);
	double d20 = v2.dot(v0);
	double d21 = v2.dot(v1);

	double denom = d00 * d11 - d01 * d01; //determinant

	double u = (d11 * d20 - d01 * d21) / denom;
	double v = (d00 * d21 - d01 * d20) / denom;

	if (u >= 0.0 && v >= 0.0 && (u + v) <= 1.0)
		return P;   // inside triangle, projection is the answer

	// ---------------------------
	// 4. Outside triangle → check all 3 edges
	// ---------------------------
	Eigen::Vector3d Pab = closestPointOnSegment(Q, A, B);
	Eigen::Vector3d Pbc = closestPointOnSegment(Q, B, C);
	Eigen::Vector3d Pca = closestPointOnSegment(Q, C, A);

	double dab = (Q - Pab).squaredNorm();
	double dbc = (Q - Pbc).squaredNorm();
	double dca = (Q - Pca).squaredNorm();

	// ---------------------------
	// 5. Return closest edge point
	// ---------------------------
	if (dab < dbc && dab < dca) return Pab;
	if (dbc < dca)              return Pbc;
	return Pca;
}

void BVH::build(const std::vector<std::array<int, 3>>& triangles, const std::vector<HEVertex>& vertices)
{
	nodes_.clear();

	tris_ = triangles;
	vertices_.clear();
	vertices_.reserve(vertices.size());
	for (const auto& v : vertices)
	{
		vertices_.push_back(Eigen::Vector3d(v.x, v.y, v.z));
	}
	triangles_.resize(tris_.size());


	for (int i = 0; i < tris_.size(); i++)
	{
		triangles_[i] = i;
	}
	int count = triangles.size();

	root_ = buildRecursive(
		0,
		count,
		0
	);
}

RayHit BVH::rayIntersect(const Eigen::Vector3d& origin, const Eigen::Vector3d& d)
{
	RayHit h;
	h.hit = false;
	h.distance = std::numeric_limits<double>::infinity();
	h.tIndex = -1;
	h.hitPoint = Eigen::Vector3d::Zero();

	rayRecursive(root_, origin, d, h);

	return h;
}

int BVH::countRayIntersections(const Eigen::Vector3d& origin, const Eigen::Vector3d& d)
{
	int count = 0;
	countRayRecursive(root_, origin, d, count);
	return count;
}

ClosestPointResult BVH::closestPoint(const Eigen::Vector3d& query)
{
	ClosestPointResult result;
	result.point = Eigen::Vector3d::Zero();
	result.closestTriangle = -1;
	result.distance = std::numeric_limits<double>::infinity();
	closestPointRecursive(root_, query, result);
	return result;
}

int BVH::buildRecursive(int start, int count, int depth)
{
	

	BVHNode node;
	node.triStart = start;
	node.triCount = count;

	node.left = -1;
	node.right = -1;

	// empty bounding box
	node.Bbox.min = Eigen::Vector3d(
		std::numeric_limits<double>::infinity(),
		std::numeric_limits<double>::infinity(),
		std::numeric_limits<double>::infinity()
	);

	node.Bbox.max = Eigen::Vector3d(
		-std::numeric_limits<double>::infinity(),
		-std::numeric_limits<double>::infinity(),
		-std::numeric_limits<double>::infinity()
	);

	auto expand = [&](const Eigen::Vector3d& p)
		{
			node.Bbox.min.x() = std::min(node.Bbox.min.x(), p.x());
			node.Bbox.min.y() = std::min(node.Bbox.min.y(), p.y());
			node.Bbox.min.z() = std::min(node.Bbox.min.z(), p.z());

			node.Bbox.max.x() = std::max(node.Bbox.max.x(), p.x());
			node.Bbox.max.y() = std::max(node.Bbox.max.y(), p.y());
			node.Bbox.max.z() = std::max(node.Bbox.max.z(), p.z());
		};
	std::vector<TriangleCentroid> data;
	data.reserve(count);

	for (int i = start; i < start + count; i++) {
		const auto& tri = tris_[triangles_[i]];
		const auto& A = vertices_[tri[0]];
		const auto& B = vertices_[tri[1]];
		const auto& C = vertices_[tri[2]];

		Eigen::Vector3d centroid = (A + B + C) / 3.0;
		data.push_back({ triangles_[i] , centroid });


		expand(A);
		expand(B);
		expand(C);
		
   }
	const int leafSize = 8;

	if (count <= leafSize)
	{
		int nodeIndex = nodes_.size();
		nodes_.push_back(node);
		return nodeIndex;
	}
	int axis = depth % 3;
	std::sort(data.begin() ,
		data.end() , 
		[axis](const TriangleCentroid& a , const TriangleCentroid& b) {
			return a.centroid[axis] < b.centroid[axis];
		}
	);
	for (int i = 0; i < count; i++)
	{
		triangles_[start + i] = data[i].triId;
	}
	std::vector<AABB> prefix(count);
	std::vector<AABB> suffix(count);

	prefix[0] = triBoundingBox(triangles_[start]);
	suffix[count - 1] = triBoundingBox(triangles_[start + count - 1]);
	for (int i = 1; i < count ; i++) {
		prefix[i] = AABB::merge(prefix[i - 1], triBoundingBox(triangles_[start+ i]));
	}
	for (int i = count - 2; i >= 0; i--) {
		suffix[i] = AABB::merge(suffix[i + 1], triBoundingBox(triangles_[start + i]));
	}
	double bestCost = std::numeric_limits<double>::infinity();
	int bestSplit = -1;
	for (int i = 0; i < count - 1; i++) {
		AABB leftBox = prefix[i];
		AABB rightBox = suffix[i + 1];
		int leftCount = i + 1;
		int rightCount = count - leftCount;
		double cost = surfaceArea(leftBox) * leftCount + surfaceArea(rightBox) * rightCount;

		if (cost < bestCost)
		{
			bestCost = cost;
			bestSplit = i;
		}
	}
	int leftCount = bestSplit + 1;
	int rightCount = count - leftCount;

	int leftChild = buildRecursive(start, leftCount, depth + 1);
	int rightChild = buildRecursive(start + leftCount, rightCount, depth + 1);

	node.left = leftChild;
	node.right = rightChild;

	int nodeIndex = nodes_.size();
	nodes_.push_back(node);
	return nodeIndex;




}

void BVH::rayRecursive(int nodeIndex, const Eigen::Vector3d& origin, const Eigen::Vector3d& d, RayHit& hit)
{
	const BVHNode& node = nodes_[nodeIndex];

	if (!intersectAABB(node.Bbox, origin, d))
		return;

	bool isLeaf = (node.left == -1 && node.right == -1);

	if (isLeaf)
	{
		int start = node.triStart;
		int end = start + node.triCount;

		for (int i = start; i < end; i++)
		{
			int triId = triangles_[i];

			double t;
			if (intersectTriangle(triId, origin, d, t))
			{
				if (!hit.hit || t < hit.distance)
				{
					hit.hit = true;
					hit.distance = t;
					hit.tIndex = triId;
					hit.hitPoint = origin + t * d;
				}
			}
		}

		return;
	}

	if (node.left != -1)
	{
		rayRecursive(node.left, origin, d, hit);
	}

	if (node.right != -1)
	{
		rayRecursive(node.right, origin, d, hit);
	}

}

void BVH::countRayRecursive(int nodeIndex, const Eigen::Vector3d& origin, const Eigen::Vector3d& d, int& count)
{
	const BVHNode& node = nodes_[nodeIndex];
	if (!intersectAABB(node.Bbox, origin, d))
		return;
	bool isLeaf = (node.left == -1 && node.right == -1);
	if (isLeaf)
	{
		int start = node.triStart;
		int end = start + node.triCount;
		for (int i = start; i < end; i++)
		{
			int triId = triangles_[i];
			double t;
			if (intersectTriangle(triId, origin, d, t))
			{
				if (t > 1e-4) // skip self-hits
					count++;
			}
		}
		return;
	}
	if (node.left != -1)
		countRayRecursive(node.left, origin, d, count);
	if (node.right != -1)
		countRayRecursive(node.right, origin, d, count);
}

void BVH::closestPointRecursive(int nodeIndex, const Eigen::Vector3d& query, ClosestPointResult& result)
{
	const auto& node = nodes_[nodeIndex];
	const bool leaf = node.left == -1 && node.right == -1;
	auto box = node.Bbox;
	double d = distanceToAABB(query, box);
	if (d > result.distance) return;
	if (leaf) {
		int start = node.triStart;
		int end = node.triStart + node.triCount;
		for (int i = start; i < end; i++) {
			int triId = triangles_[i];
			const auto& A = vertices_[tris_[triId][0]];
			const auto& B = vertices_[tris_[triId][1]];
			const auto& C = vertices_[tris_[triId][2]];
			const auto p = closestPointOnTriangle(query, A, B, C);
			double distance = (query - p).squaredNorm();
			if (distance < result.distance) {
				result.distance = distance;
				result.closestTriangle = triId;
				result.point = p;
			}

		}
	}
	if (node.left != -1) {
		closestPointRecursive(node.left, query, result);
	}

	if (node.right != -1) {
		closestPointRecursive(node.right, query, result);
	}


}

double distanceToAABB(const Eigen::Vector3d& point, const AABB& box)
{
	double dx = 0.0;
	double dy = 0.0;
	double dz = 0.0;

	if (point.x() < box.min.x())
		dx = box.min.x() - point.x();
	else if (point.x() > box.max.x())
		dx = point.x() - box.max.x();

	if (point.y() < box.min.y())
		dy = box.min.y() - point.y();                           /* these three conditions just calculates the distance between the query point
	                                                           and the bounding box we do it for the 3 axes x y an z every axis adds a distance 
															   for x its dx for y its dy for z its dz*/
	else if (point.y() > box.max.y())
		dy = point.y() - box.max.y();

	if (point.z() < box.min.z())
		dz = box.min.z() - point.z();
	else if (point.z() > box.max.z())
		dz = point.z() - box.max.z();
	// notice that if the two condtions for each axis is wrong that means the point is inside the axis range  of the box so d becomes zero for that axis
	

	return dx * dx + dy * dy + dz * dz; // this gives us the actual squared distance between the point and the box , if all the conditions for the 3 
	// axes are false then dx and dy and dz are zeros and the resulting final distance will be 0 which means the point is inside the box already
}
