#pragma once
#include <Eigen/Dense>
#include <vector>
#include <queue>




struct KDNode {
  int pointIndex;
  int axis;
  int left; 
  int right;


};
struct KDResult {
	int pointIndex;
	double distance;

	bool operator<(const KDResult& other) const {
		return distance < other.distance;
	}

};
class KDTree {
public:
	void buildTree(const std::vector<Eigen::Vector3d>& points);
	std::vector<KDResult> KNN(const Eigen::Vector3d& point, int k) const ;
	std::vector<KDResult> RadiusSearch(const Eigen::Vector3d& point, double r) const ;
private:
	std::vector<KDNode> nodes_;
	std::vector<Eigen::Vector3d> points_;
	int root_;

	int buildRecursive(std::vector<int>& indices,
		int start,
		int end,
		int depth);
	void kNNRecursive(int nodeIndex , const Eigen::Vector3d& query, int k , std::priority_queue<KDResult>& heap) const;
	void radiusRecursive(int nodeIndex , const Eigen::Vector3d& query , double r , std::vector<KDResult>& results) const;
	

};
