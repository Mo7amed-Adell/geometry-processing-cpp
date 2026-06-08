#include "KDTree.h"
#include <algorithm>
#include <queue>
#include <cmath>

void KDTree::buildTree(const std::vector<Eigen::Vector3d>& points)
{
    nodes_.clear();
    points_ = points;
    std::vector<int> indices;
    for (int i = 0; i < points_.size(); i++) {
        indices.push_back(i);
    }
    int start = 0;
    int end = indices.size();
    int depth = 0;
    root_ = buildRecursive(indices, start, end, depth);

}


int KDTree::buildRecursive(std::vector<int>& indices, int start, int end, int depth)
{
    if (start >= end ) return -1;

    int axis = depth % 3 ;

    std::sort(indices.begin() + start, indices.begin() + end,
        [&](int a, int b) {
            return points_[a][axis] < points_[b][axis];
        });

    // 4. Pick median
    int mid = (start + end) / 2;

    // 5. Create node
    KDNode node;
    node.pointIndex = indices[mid];
    node.axis = axis;
    node.left = -1;
    node.right = -1;

    // 6. Store node in nodes_ vector
    int nodeIndex = nodes_.size();
    nodes_.push_back(node);

    // 7. Build left subtree
    nodes_[nodeIndex].left =
        buildRecursive(indices,
            start,
            mid,
            depth + 1);

    // 8. Build right subtree
    nodes_[nodeIndex].right =
        buildRecursive(indices,
            mid + 1,
            end,
            depth + 1);

    // 9. Return current node index
    return nodeIndex;

}

void KDTree::kNNRecursive(int nodeIndex, const Eigen::Vector3d& query, int k, std::priority_queue<KDResult>& heap) const
{
    if (nodeIndex == -1) return;
    auto Node = nodes_[nodeIndex];
    Eigen::Vector3d diff = query - points_[Node.pointIndex];
    double distSq = diff.squaredNorm();
    KDResult result;
    result.pointIndex = Node.pointIndex;
    result.distance = distSq;

    if (heap.size() < k) {
        heap.push(result);
    }
    else if (result.distance < heap.top().distance) {
        heap.pop();
        heap.push(result);
    }
    int axis = Node.axis;
    double diffSplit = query[axis] - points_[Node.pointIndex][axis];

    int nearChild = (diffSplit <= 0) ? Node.left : Node.right;
    int farChild = (diffSplit <= 0) ? Node.right : Node.left;

    kNNRecursive(nearChild, query, k, heap);
    
    if ( heap.size() < k || (diffSplit * diffSplit) < heap.top().distance ) {
        kNNRecursive(farChild, query, k, heap);

    }

    

}
void KDTree::radiusRecursive(int nodeIndex, const Eigen::Vector3d& query, double r, std::vector<KDResult>& results) const
{
    if (nodeIndex == -1) return;
    auto Node = nodes_[nodeIndex];
    Eigen::Vector3d diff = query - points_[Node.pointIndex];
    double distSq = diff.squaredNorm();
    KDResult result;
    result.pointIndex = Node.pointIndex;
    result.distance = distSq;
    if (result.distance <= r * r) {
        results.push_back(result);
    }

    int axis = Node.axis;
    double diffSplit = query[axis] - points_[Node.pointIndex][axis];

    int nearChild = (diffSplit <= 0) ? Node.left : Node.right;
    int farChild = (diffSplit <= 0) ? Node.right : Node.left;
    radiusRecursive(nearChild, query, r, results);
    if ((diffSplit * diffSplit) <= r * r) {
        radiusRecursive(farChild, query, r, results);
    }




}
std::vector<KDResult> KDTree::KNN(const Eigen::Vector3d& point, int k) const
{
    std::priority_queue<KDResult> heap;
    kNNRecursive(root_, point , k, heap);
    std::vector<KDResult> results;
    while (!heap.empty()) {
        results.push_back(heap.top());
        heap.pop();
    }
    std::sort(results.begin(), results.end());
    return results;
}

std::vector<KDResult> KDTree::RadiusSearch(const Eigen::Vector3d& point, double r) const
{
    std::vector<KDResult> results;
    radiusRecursive(root_, point, r, results);
    std::sort(results.begin(), results.end());
    return results;

}



