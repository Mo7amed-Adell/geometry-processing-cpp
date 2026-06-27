#pragma once
#include <Eigen/Dense>
#include <vector>
#include "../HalfEdgeMesh.h"

struct AABB {
	Eigen::Vector3d min;
	Eigen::Vector3d max;

	static AABB triangleAABB(
		const Eigen::Vector3d& A,
		const Eigen::Vector3d& B,
		const Eigen::Vector3d& C);
	

	static AABB merge(const AABB& a, const AABB& b);
};

struct BVHNode {
	int triStart;
	int triCount;
	AABB Bbox;
	int left; 
	int right;
};

struct RayHit {
	bool hit;
	Eigen::Vector3d hitPoint;
	double distance;
	int tIndex;
};

struct TriangleCentroid
{
	int triId;
	Eigen::Vector3d centroid;
};

struct ClosestPointResult {
	Eigen::Vector3d point;
	int closestTriangle;
	double distance;
};
class BVH {
public:
	void build(const std::vector<std::array<int, 3>>& triangles, const std::vector<HEVertex>& vertices);
	RayHit rayIntersect(const Eigen::Vector3d& origin, const Eigen::Vector3d& d);
	int countRayIntersections(const Eigen::Vector3d& origin, const Eigen::Vector3d& d);
	ClosestPointResult closestPoint(const Eigen::Vector3d& query);

private:
	std::vector<BVHNode> nodes_;
	std::vector<int> triangles_;
	std::vector<Eigen::Vector3d> vertices_;
	std::vector<std::array<int, 3>> tris_;
	int root_;

	int buildRecursive(int start, int count, int depth);

	void rayRecursive(int nodeIndex, const Eigen::Vector3d& origin, const Eigen::Vector3d& d, RayHit& hit);

	void countRayRecursive(int nodeIndex, const Eigen::Vector3d& origin, const Eigen::Vector3d& d, int& count);

	void closestPointRecursive(int nodeIndex, const Eigen::Vector3d& query, ClosestPointResult& result);

	AABB triBoundingBox(int triId);

	AABB mergeTriangles(int triIdA, int triIdB);

	double surfaceArea(const AABB& box);

	bool intersectAABB(
		const AABB& box,
		const Eigen::Vector3d& origin,
		const Eigen::Vector3d& dir
	);

	bool intersectTriangle(
		int triId,
		const Eigen::Vector3d& origin,
		const Eigen::Vector3d& dir,
		double& t
	);
	Eigen::Vector3d closestPointOnTriangle(
		const Eigen::Vector3d& Q,
		const Eigen::Vector3d& A,
		const Eigen::Vector3d& B,
		const Eigen::Vector3d& C);
};
double distanceToAABB(
	const Eigen::Vector3d& point,
	const AABB& box);
