/*
 *  Copyright (c) 2003-2008, Shoichi Hasegawa and Springhead development team 
 *  All rights reserved.
 *  This software is free software. You can freely use, distribute and modify this 
 *  software. Please deal with this software under one of the following licenses: 
 *  This license itself, Boost Software License, The MIT License, The BSD License.   
 */
#pragma warning(disable: 4996)  // 抑制 fopen 安全警告
#include <Collision/CDTriangleMesh.h>
#include <algorithm>
#include <queue>
#include <limits>
#include <cmath>
#include <fstream>

namespace Spr {

//============================================================================
// 常數定義
//============================================================================

const float EPSILON = 1e-6f;
const float INFINITY_F = std::numeric_limits<float>::max();

//============================================================================
// CDCollisionResult 輔助函數
//============================================================================

// void CDCollisionResult::ComputeAverageNormal() {
//     if (contacts.empty()) return;
//     averageNormal = Vec3f();
//     for (size_t i = 0; i < contacts.size(); i++) {
//         averageNormal += contacts[i].normal;
//     }
//     averageNormal.unitize();
// }
void CDCollisionResult::ComputeAverageNormal() {
    if (contacts.empty()) return;
    averageNormal = Vec3f();
    float totalWeight = 0.0f;

    for (size_t i = 0; i < contacts.size(); i++) {
        // 使用深度平方作為權重，大幅增加深層穿透的影響力
        float weight = contacts[i].depth * contacts[i].depth + 1e-6f; 
        averageNormal += contacts[i].normal * weight;
        totalWeight += weight;
    }

    if (totalWeight > 1e-9f) {
        averageNormal.unitize();
    } else {
        averageNormal = contacts[0].normal; // 保底方案
    }
}

//============================================================================
// CDTriangleMesh 建構與初始化
//============================================================================

CDTriangleMesh::CDTriangleMesh() 
    : curPos(0), metricsValid(false) {
    volume = 0.0f;
    center = Vec3f();
    inertia = Matrix3f::Zero();
}

CDTriangleMesh::CDTriangleMesh(const CDTriangleMeshDesc& desc) 
    : curPos(0), metricsValid(false) {
    volume = 0.0f;
    center = Vec3f();
    inertia = Matrix3f::Zero();
    SetDesc(&desc);
}

CDTriangleMesh::~CDTriangleMesh() {
}

//============================================================================
// 描述符介面實作
//============================================================================

void CDTriangleMesh::SetDesc(const void* ptr) {
    CDConvex::SetDesc(ptr);
    const CDTriangleMeshDesc* desc = (const CDTriangleMeshDesc*)ptr;
    BuildFromDesc(*desc);
}

bool CDTriangleMesh::GetDesc(void* ptr) const {
    CDTriangleMeshDesc* desc = (CDTriangleMeshDesc*)ptr;
    desc->vertices.resize(vertices.size());
    for (size_t i = 0; i < vertices.size(); i++) {
        desc->vertices[i] = vertices[i].position;
    }
    desc->indices.resize(triangles.size() * 3);
    for (size_t i = 0; i < triangles.size(); i++) {
        desc->indices[i * 3 + 0] = triangles[i].vertices[0];
        desc->indices[i * 3 + 1] = triangles[i].vertices[1];
        desc->indices[i * 3 + 2] = triangles[i].vertices[2];
    }
    return CDConvex::GetDesc(ptr);
}

void CDTriangleMesh::BuildFromDesc(const CDTriangleMeshDesc& desc) {
    FILE* f = fopen("C:/Users/wei/Desktop/collision_detect.txt", "a");
    if (f) {
        fprintf(f, "\n[TRACE] BuildFromDesc() 開始 - 頂點數: %d, 索引數: %d\n", 
            (int)desc.vertices.size(), (int)desc.indices.size());
        fclose(f);
    }
    
    vertices.clear();
    triangles.clear();
    edges.clear();
    bvhNodes.clear();
    
    // 建立頂點
    vertices.resize(desc.vertices.size());
    for (size_t i = 0; i < desc.vertices.size(); i++) {
        vertices[i].position = desc.vertices[i];
    }
    
    // 建立三角形
    int numTriangles = (int)desc.indices.size() / 3;
    triangles.resize(numTriangles);
    for (int i = 0; i < numTriangles; i++) {
        triangles[i].vertices[0] = desc.indices[i * 3 + 0];
        triangles[i].vertices[1] = desc.indices[i * 3 + 1];
        triangles[i].vertices[2] = desc.indices[i * 3 + 2];
    }
    
    UpdateTopology();
    if (desc.autoComputeNormals) {
        ComputeNormals();
    }
    
    // ★★★ 詳細調試:輸出所有三角形信息 ★★★
    FILE* debugFile = fopen("C:/Users/wei/Desktop/triangle_debug.txt", "w");
    if (debugFile) {
        fprintf(debugFile, "=== Triangle Mesh Debug Info ===\n");
        fprintf(debugFile, "Total Vertices: %d\n", (int)vertices.size());
        fprintf(debugFile, "Total Triangles: %d\n\n", (int)triangles.size());
        
        for (int i = 0; i < (int)triangles.size(); i++) {
            const CDTriangleFace& tri = triangles[i];
            fprintf(debugFile, "Triangle %d:\n", i);
            fprintf(debugFile, "  Vertex Indices: [%d, %d, %d]\n", 
                tri.vertices[0], tri.vertices[1], tri.vertices[2]);
            
            const Vec3f& v0 = vertices[tri.vertices[0]].position;
            const Vec3f& v1 = vertices[tri.vertices[1]].position;
            const Vec3f& v2 = vertices[tri.vertices[2]].position;
            
            fprintf(debugFile, "  V0: (%.3f, %.3f, %.3f)\n", v0.x, v0.y, v0.z);
            fprintf(debugFile, "  V1: (%.3f, %.3f, %.3f)\n", v1.x, v1.y, v1.z);
            fprintf(debugFile, "  V2: (%.3f, %.3f, %.3f)\n", v2.x, v2.y, v2.z);
            fprintf(debugFile, "  Normal: (%.3f, %.3f, %.3f)\n", 
                tri.normal.x, tri.normal.y, tri.normal.z);
            fprintf(debugFile, "  Centroid: (%.3f, %.3f, %.3f)\n", 
                tri.centroid.x, tri.centroid.y, tri.centroid.z);
            fprintf(debugFile, "  Area: %.4f\n\n", tri.area);
        }
        fclose(debugFile);
    }
    
    BuildBVH();
    InvalidateMetrics();
    bboxReady = false;
}

//============================================================================
// 拓撲更新
//============================================================================

void CDTriangleMesh::UpdateTopology() {
    edges.clear();
    
    // 清除舊的鄰接資訊
    for (size_t i = 0; i < vertices.size(); i++) {
        vertices[i].adjacentFaces.clear();
        vertices[i].adjacentVerts.clear();
    }
    
    // 建立頂點到面的鄰接關係
    for (int i = 0; i < (int)triangles.size(); i++) {
        CDTriangleFace& tri = triangles[i];
        
        for (int j = 0; j < 3; j++) {
            vertices[tri.vertices[j]].adjacentFaces.push_back(i);
        }
        
        AddEdge(tri.vertices[0], tri.vertices[1], i);
        AddEdge(tri.vertices[1], tri.vertices[2], i);
        AddEdge(tri.vertices[2], tri.vertices[0], i);
    }
    
    // 建立頂點到頂點的鄰接關係
    for (int i = 0; i < (int)vertices.size(); i++) {
        std::set<int> adjSet;
        for (size_t j = 0; j < vertices[i].adjacentFaces.size(); j++) {
            int faceIdx = vertices[i].adjacentFaces[j];
            const CDTriangleFace& tri = triangles[faceIdx];
            for (int k = 0; k < 3; k++) {
                if (tri.vertices[k] != i) {
                    adjSet.insert(tri.vertices[k]);
                }
            }
        }
        vertices[i].adjacentVerts.assign(adjSet.begin(), adjSet.end());
    }
}

void CDTriangleMesh::AddEdge(int v0, int v1, int faceIndex) {
    CDTriangleEdge edge(v0, v1);
    std::map<CDTriangleEdge, int>::iterator it = edges.find(edge);
    if (it == edges.end()) {
        edges[edge] = 1;
    } else {
        edges[edge]++;
    }
}

//============================================================================
// 法線計算
//============================================================================

void CDTriangleMesh::ComputeNormals() {
    // 計算三角形法線
    for (size_t i = 0; i < triangles.size(); i++) {
        ComputeTriangleProperties(triangles[i]);
    }
    
    // 計算頂點法線（面積加權平均）
    for (size_t i = 0; i < vertices.size(); i++) {
        vertices[i].normal = Vec3f();
        for (size_t j = 0; j < vertices[i].adjacentFaces.size(); j++) {
            int faceIdx = vertices[i].adjacentFaces[j];
            const CDTriangleFace& tri = triangles[faceIdx];
            vertices[i].normal += tri.normal * tri.area;
        }
        float len = vertices[i].normal.norm();
        if (len > EPSILON) {
            vertices[i].normal /= len;
        } else {
            vertices[i].normal = Vec3f(0, 1, 0);
        }
    }
}

void CDTriangleMesh::ComputeTriangleProperties(CDTriangleFace& tri) {
    const Vec3f& v0 = vertices[tri.vertices[0]].position;
    const Vec3f& v1 = vertices[tri.vertices[1]].position;
    const Vec3f& v2 = vertices[tri.vertices[2]].position;
    
    Vec3f edge1 = v1 - v0;
    Vec3f edge2 = v2 - v0;
    tri.normal = edge1 % edge2;  // 外積運算子
    
    tri.area = tri.normal.norm() * 0.5f;
    
    if (tri.area > EPSILON) {
        tri.normal /= (tri.area * 2.0f);
    } else {
        tri.normal = Vec3f(0, 1, 0);
    }
    
    tri.centroid = (v0 + v1 + v2) / 3.0f;
}

//============================================================================
// BVH 建構
//============================================================================

void CDTriangleMesh::BuildBVH() {
    FILE* f = fopen("C:/Users/wei/Desktop/collision_detect.txt", "a");
    if (f) {
        fprintf(f, "[TRACE] BuildBVH() 開始 - 三角形數: %d\n", (int)triangles.size());
        fclose(f);
    }
    
    bvhNodes.clear();
    if (triangles.empty()) return;
    
    BuildBVHRecursive(0, (int)triangles.size(), 0);
    
    f = fopen("C:/Users/wei/Desktop/collision_detect.txt", "a");
    if (f) {
        fprintf(f, "[TRACE] BuildBVH() 完成 - BVH節點數: %d\n", (int)bvhNodes.size());
        fclose(f);
    }
}

int CDTriangleMesh::BuildBVHRecursive(int start, int end, int depth) {
    int nodeIndex = (int)bvhNodes.size();
    bvhNodes.push_back(BVHNode());
    BVHNode& node = bvhNodes[nodeIndex];
    
    // 計算包圍盒
    node.bboxMin = Vec3f(INFINITY_F, INFINITY_F, INFINITY_F);
    node.bboxMax = Vec3f(-INFINITY_F, -INFINITY_F, -INFINITY_F);
    
    for (int i = start; i < end; i++) {
        const CDTriangleFace& tri = triangles[i];
        for (int j = 0; j < 3; j++) {
            const Vec3f& v = vertices[tri.vertices[j]].position;
            node.bboxMin.x = std::min(node.bboxMin.x, v.x);
            node.bboxMin.y = std::min(node.bboxMin.y, v.y);
            node.bboxMin.z = std::min(node.bboxMin.z, v.z);
            node.bboxMax.x = std::max(node.bboxMax.x, v.x);
            node.bboxMax.y = std::max(node.bboxMax.y, v.y);
            node.bboxMax.z = std::max(node.bboxMax.z, v.z);
        }
    }
    
    int numTriangles = end - start;
    if (numTriangles <= 1 || depth > 20) {
        // ★★★ 修正:儲存三角形範圍,不再丟失任何三角形 ★★★
        node.isLeaf = true;
        node.triangleStart = start;
        node.triangleEnd = end;  // 儲存整個範圍,即使有多個三角形
        return nodeIndex;
    }
    
    // 選擇分割軸（最長軸）
    Vec3f extent = node.bboxMax - node.bboxMin;
    int axis = 0;
    if (extent.y > extent.x) axis = 1;
    if (extent.z > extent[axis]) axis = 2;
    
    // 在中點分割
    float splitPos = (node.bboxMin[axis] + node.bboxMax[axis]) * 0.5f;
    int mid = start;
    for (int i = start; i < end; i++) {
        if (triangles[i].centroid[axis] < splitPos) {
            std::swap(triangles[i], triangles[mid]);
            mid++;
        }
    }
    
    // 避免退化情況
    if (mid == start || mid == end) {
        mid = (start + end) / 2;
    }
    
    // 遞迴建構子節點
    node.leftChild = BuildBVHRecursive(start, mid, depth + 1);
    node.rightChild = BuildBVHRecursive(mid, end, depth + 1);
    
    return nodeIndex;
}

//============================================================================
// CDShape 虛擬函數實作
//============================================================================

float CDTriangleMesh::CalcVolume() {
    CalcMetrics();
    return volume;
}

Vec3f CDTriangleMesh::CalcCenterOfMass() {
    CalcMetrics();
    return center;
}

Matrix3f CDTriangleMesh::CalcMomentOfInertia() {
    CalcMetrics();
    return inertia;
}

void CDTriangleMesh::CalcMetrics() {
    if (metricsValid) return;
    
    volume = 0.0f;
    center = Vec3f();
    inertia = Matrix3f::Zero();
    
    // 使用四面體分解計算體積、重心、慣性張量
    for (size_t i = 0; i < triangles.size(); i++) {
        const CDTriangleFace& tri = triangles[i];
        const Vec3f& v0 = vertices[tri.vertices[0]].position;
        const Vec3f& v1 = vertices[tri.vertices[1]].position;
        const Vec3f& v2 = vertices[tri.vertices[2]].position;
        
        // 計算四面體體積（帶符號）
        float signedVol = SignedVolumeOfTriangle(v0, v1, v2);
        volume += signedVol;
        center += signedVol * (v0 + v1 + v2) / 4.0f;
        
        // 計算四面體慣性張量
        inertia += signedVol * CDShape::CalcTetrahedronInertia(v0, v1, v2);
    }
    
    if (std::abs(volume) > EPSILON) {
        center /= volume;
        
        // 轉換到質心座標系
        Matrix3f cross = Matrix3f::Cross(center);
        inertia += volume * (cross * cross);
    }
    
    metricsValid = true;
}

float CDTriangleMesh::SignedVolumeOfTriangle(const Vec3f& p1, const Vec3f& p2, const Vec3f& p3) const {
    return (p1 * (p2 % p3)) / 6.0f;
}

bool CDTriangleMesh::IsInside(const Vec3f& p) {
    // 射線法：從點發射射線，計算與網格的交點數
    Vec3f dir(1.0f, 0.0f, 0.0f);
    Vec3f results[100000];
    float offsets[100000];
    
    int hits = LineIntersect(p, dir, results, offsets);
    
    // 計算前方的交點數
    int frontHits = 0;
    for (int i = 0; i < hits; i++) {
        if (offsets[i] > EPSILON) frontHits++;
    }
    
    // 奇數個交點表示在內部
    return (frontHits % 2) == 1;
}

int CDTriangleMesh::LineIntersect(const Vec3f& origin, const Vec3f& dir, 
                                   Vec3f* result, float* offset) {
    // [DEBUG] BVH 停用 - 強制暴力遍歷所有三角形
    // if (bvhNodes.empty()) return 0;
    // int hitCount = 0;
    // IntersectBVH(origin, dir, 0, result, offset, hitCount);
    // return hitCount;

    int hitCount = 0;
    for (int i = 0; i < (int)triangles.size(); i++) {
        Vec3f hitPoint;
        float t;
        if (RayTriangleIntersect(origin, dir, i, hitPoint, t)) {
            if (hitCount < 100000) {
                result[hitCount] = hitPoint;
                offset[hitCount] = t;
                hitCount++;
            }
        }
    }
    return hitCount;
}

bool CDTriangleMesh::IntersectBVH(const Vec3f& origin, const Vec3f& dir, int nodeIndex,
                                   Vec3f* result, float* offset, int& hitCount) const {
    if (nodeIndex < 0 || nodeIndex >= (int)bvhNodes.size()) return false;
    
    const BVHNode& node = bvhNodes[nodeIndex];
    
    // AABB 與射線相交測試
    float tmin = 0.0f, tmax = INFINITY_F;
    for (int i = 0; i < 3; i++) {
        if (std::abs(dir[i]) < EPSILON) {
            if (origin[i] < node.bboxMin[i] || origin[i] > node.bboxMax[i])
                return false;
        } else {
            float t1 = (node.bboxMin[i] - origin[i]) / dir[i];
            float t2 = (node.bboxMax[i] - origin[i]) / dir[i];
            if (t1 > t2) std::swap(t1, t2);
            tmin = std::max(tmin, t1);
            tmax = std::min(tmax, t2);
            if (tmin > tmax) return false;
        }
    }
    
    if (node.isLeaf) {
        // ★★★ 修正:遍歷範圍內的所有三角形 ★★★
        bool foundHit = false;
        for (int i = node.triangleStart; i < node.triangleEnd; i++) {
            Vec3f hitPoint;
            float t;
            if (RayTriangleIntersect(origin, dir, i, hitPoint, t)) {
                if (hitCount < 100000) {  // 避免溢位
                    result[hitCount] = hitPoint;
                    offset[hitCount] = t;
                    hitCount++;
                    foundHit = true;
                }
            }
        }
        return foundHit;
    }
    
    // 遞迴處理子節點
    bool hit = false;
    if (node.leftChild >= 0) {
        hit |= IntersectBVH(origin, dir, node.leftChild, result, offset, hitCount);
    }
    if (node.rightChild >= 0 && hitCount < 100000) {  // 避免過多遞迴
        hit |= IntersectBVH(origin, dir, node.rightChild, result, offset, hitCount);
    }
    
    return hit;
}

bool CDTriangleMesh::RayTriangleIntersect(const Vec3f& origin, const Vec3f& dir, 
                                           int triIndex, Vec3f& hitPoint, float& t) const {
    const CDTriangleFace& tri = triangles[triIndex];
    const Vec3f& v0 = vertices[tri.vertices[0]].position;
    const Vec3f& v1 = vertices[tri.vertices[1]].position;
    const Vec3f& v2 = vertices[tri.vertices[2]].position;
    
    // Möller-Trumbore 演算法
    Vec3f edge1 = v1 - v0;
    Vec3f edge2 = v2 - v0;
    Vec3f h = dir % edge2;
    float a = edge1 * h;
    
    if (std::abs(a) < EPSILON) return false;
    
    float f = 1.0f / a;
    Vec3f s = origin - v0;
    float u = f * (s * h);
    
    if (u < 0.0f || u > 1.0f) return false;
    
    Vec3f q = s % edge1;
    float v = f * (dir * q);
    
    if (v < 0.0f || u + v > 1.0f) return false;
    
    t = f * (edge2 * q);
    
    if (t > EPSILON) {
        hitPoint = origin + dir * t;
        return true;
    }
    
    return false;
}

//============================================================================
// CDConvex 虛擬函數實作
//============================================================================

void CDTriangleMesh::CalcBBox(Vec3f& min, Vec3f& max, const Posed& pose) {
	// ★★★ 強制文件診斷（每次都寫入）★★★
	FILE* debugFile = fopen("C:/Users/wei/Desktop/aabb_debug.txt", "a");
	if (debugFile) {
		fprintf(debugFile, "=== CalcAbstBox CALLED ===\n");
		fclose(debugFile);
	}
	
	if (vertices.empty()) {
        min = pose.Pos();
        max = pose.Pos();
		debugFile = fopen("C:/Users/wei/Desktop/aabb_debug.txt", "a");
		if (debugFile) {
			fprintf(debugFile, "CalcAbstBox: Vertices empty!\n");
			fclose(debugFile);
		}
        return;
    }
    
    min = Vec3f(INFINITY_F, INFINITY_F, INFINITY_F);
    max = Vec3f(-INFINITY_F, -INFINITY_F, -INFINITY_F);
    
    // 如果有 BVH，使用根節點的包圍盒進行變換（更快）
    if (!bvhNodes.empty()) {
        const BVHNode& root = bvhNodes[0];
        
        // 構造局部包圍盒的 8 個角點
        Vec3f corners[8];
        corners[0] = Vec3f(root.bboxMin.x, root.bboxMin.y, root.bboxMin.z);
        corners[1] = Vec3f(root.bboxMax.x, root.bboxMin.y, root.bboxMin.z);
        corners[2] = Vec3f(root.bboxMin.x, root.bboxMax.y, root.bboxMin.z);
        corners[3] = Vec3f(root.bboxMax.x, root.bboxMax.y, root.bboxMin.z);
        corners[4] = Vec3f(root.bboxMin.x, root.bboxMin.y, root.bboxMax.z);
        corners[5] = Vec3f(root.bboxMax.x, root.bboxMin.y, root.bboxMax.z);
        corners[6] = Vec3f(root.bboxMin.x, root.bboxMax.y, root.bboxMax.z);
        corners[7] = Vec3f(root.bboxMax.x, root.bboxMax.y, root.bboxMax.z);
        
        // 變換每个角点并更新世界包圍盒
        for (int i = 0; i < 8; i++) {
            Vec3f p = pose * corners[i];
            
            if (p.x < min.x) min.x = p.x;
            if (p.x > max.x) max.x = p.x;
            
            if (p.y < min.y) min.y = p.y;
            if (p.y > max.y) max.y = p.y;
            
            if (p.z < min.z) min.z = p.z;
            if (p.z > max.z) max.z = p.z;
        }
    } else {
        // 如果沒有 BVH，遍歷所有頂點（備用方案）
		debugFile = fopen("C:/Users/wei/Desktop/aabb_debug.txt", "a");
		if (debugFile) {
			fprintf(debugFile, "CalcAbstBox: No BVH, using vertices (%d)\n", (int)vertices.size());
			fclose(debugFile);
		}
		
        for (size_t i = 0; i < vertices.size(); i++) {
            Vec3f p = pose * vertices[i].position;
            
            if (p.x < min.x) min.x = p.x;
            if (p.x > max.x) max.x = p.x;
            
            if (p.y < min.y) min.y = p.y;
            if (p.y > max.y) max.y = p.y;
            
            if (p.z < min.z) min.z = p.z;
            if (p.z > max.z) max.z = p.z;
        }
    }
	
	// 記錄包圍盒結果
	debugFile = fopen("C:/Users/wei/Desktop/aabb_debug.txt", "a");
	if (debugFile) {
		fprintf(debugFile, "AABB: min(%.2f, %.2f, %.2f), max(%.2f, %.2f, %.2f)\n", 
			min.x, min.y, min.z, max.x, max.y, max.z);
		fclose(debugFile);
	}
}


int CDTriangleMesh::Support(Vec3f& w, const Vec3f& v) const {
    if (vertices.empty()) {
        w = Vec3f();
        return -1;
    }
    
    // 從 curPos 開始的爬山演算法
    int lastPos = -1;
    float h = vertices[curPos].position * v;
    float d = 0;
    int count = 0;
    
    while (count < 100000) {  // 防止無限迴圈
        const std::vector<int>& curNeighbor = vertices[curPos].adjacentVerts;
        int i = 0;
        int n = (int)curNeighbor.size();
        
        while (i != n) {
            count++;
            if (curNeighbor[i] == lastPos) {
                ++i;
            } else {
                d = vertices[curNeighbor[i]].position * v;
                if (d > h) break;
                ++i;
            }
        }
        
        if (i == n) break;  // 找到局部最大值
        
        lastPos = curPos;
        curPos = curNeighbor[i];
        h = d;
    }
    
    w = vertices[curPos].position;
    return curPos;
}

bool CDTriangleMesh::FindCutRing(CDCutRing& ring, const Posed& toW) {
    // 三角網格的切面計算較複雜，這裡提供基本實作
    // 可參考 CDConvexMesh::FindCutRing 的實作方式
    
    Posed toL = toW.Inv();
    Vec3d planePosL = toL * ring.local.Pos();
    Vec3d planeNormalL = toL.Ori() * ring.local.Ori() * Vec3d(1, 0, 0);
    
    // 判斷頂點在平面的哪一側
    std::vector<int> sign(vertices.size());
    double d = planeNormalL * planePosL;
    
    for (size_t i = 0; i < vertices.size(); i++) {
        Vec3d vtxPos = vertices[i].position;
        double vtxDist = planeNormalL * vtxPos;
        if (vtxDist > d + EPSILON) sign[i] = 1;
        else if (vtxDist < d - EPSILON) sign[i] = -1;
        else sign[i] = 0;
    }
    
    bool rv = false;
    
    // 找到跨越平面的三角形並計算交線
    for (size_t i = 0; i < triangles.size(); i++) {
        const CDTriangleFace& tri = triangles[i];
        
        // 檢查三角形是否跨越平面
        if (sign[tri.vertices[0]] == sign[tri.vertices[1]] && 
            sign[tri.vertices[0]] == sign[tri.vertices[2]]) {
            continue;  // 三個頂點在同一側，跳過
        }
        
        // 計算交線（簡化實作）
        Vec3d faceNormal = tri.normal;
        Vec3d facePos = vertices[tri.vertices[0]].position;
        double faceDist = faceNormal * (facePos - planePosL);
        
        Vec3d lineDirection = (planeNormalL % faceNormal).unit();
        double ip = planeNormalL * faceNormal;
        
        if ((ip < 1.0 - EPSILON * EPSILON) && (ip > -1.0 + EPSILON * EPSILON)) {
            double a = -faceDist * ip / (1.0 - (ip * ip));
            double b = faceDist / (1.0 - (ip * ip));
            Vec3d lineOff = a * planeNormalL + b * faceNormal;
            Vec3d lineNormal = planeNormalL % lineDirection;
            double lineDist = lineNormal * lineOff;
            
            if (finite(lineDist)) {
                Posed to2D = ring.localInv * toW;
                Vec2d lineNormal2D = (to2D.Ori() * lineNormal).sub_vector(1, Vec2d());
                
                ring.lines.push_back(CDCutLine(-lineNormal2D, -lineDist));
                rv = true;
            }
        }
    }
    
    return rv;
}

std::vector<int>& CDTriangleMesh::FindNeighbors(int vtx) {
    if (vtx >= 0 && vtx < (int)vertices.size()) {
        return vertices[vtx].adjacentVerts;
    }
    static std::vector<int> empty;
    return empty;
}

//============================================================================
// 最近點查詢
//============================================================================

Vec3f CDTriangleMesh::ClosestPoint(const Vec3f& p) const {
    Vec3f closest;
    FindClosestTriangle(p, closest);
    return closest;
}

int CDTriangleMesh::FindClosestTriangle(const Vec3f& p, Vec3f& closestPt) const {
    float minDist = INFINITY_F;
    int closestTri = -1;
    
    for (int i = 0; i < (int)triangles.size(); i++) {
        const CDTriangleFace& tri = triangles[i];
        const Vec3f& v0 = vertices[tri.vertices[0]].position;
        const Vec3f& v1 = vertices[tri.vertices[1]].position;
        const Vec3f& v2 = vertices[tri.vertices[2]].position;
        
        Vec3f pt = ClosestPointOnTriangle(p, v0, v1, v2);
        float dist = (p - pt).norm();
        
        if (dist < minDist) {
            minDist = dist;
            closestTri = i;
            closestPt = pt;
        }
    }
    
    return closestTri;
}

Vec3f CDTriangleMesh::ClosestPointOnTriangle(const Vec3f& p,
                                            const Vec3f& a, const Vec3f& b, const Vec3f& c) const {
    Vec3f ab = b - a;
    Vec3f ac = c - a;
    Vec3f ap = p - a;
    
    float d1 = ab * ap;
    float d2 = ac * ap;
    if (d1 <= 0.0f && d2 <= 0.0f) return a;
    
    Vec3f bp = p - b;
    float d3 = ab * bp;
    float d4 = ac * bp;
    if (d3 >= 0.0f && d4 <= d3) return b;
    
    float vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0f && d1 >= 0.0f && d3 <= 0.0f) {
        float v = d1 / (d1 - d3);
        return a + ab * v;
    }
    
    Vec3f cp = p - c;
    float d5 = ab * cp;
    float d6 = ac * cp;
    if (d6 >= 0.0f && d5 <= d6) return c;
    
    float vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0f && d2 >= 0.0f && d6 <= 0.0f) {
        float w = d2 / (d2 - d6);
        return a + ac * w;
    }
    
    float va = d3 * d6 - d5 * d4;
    if (va <= 0.0f && (d4 - d3) >= 0.0f && (d5 - d6) >= 0.0f) {
        float w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return b + (c - b) * w;
    }
    
    float denom = 1.0f / (va + vb + vc);
    float v = vb * denom;
    float w = vc * denom;
    return a + ab * v + ac * w;
}

Vec3f CDTriangleMesh::ClosestPointOnSegment(const Vec3f& p,
                                           const Vec3f& a, const Vec3f& b) const {
    Vec3f ab = b - a;
    float t = ((p - a) * ab) / (ab * ab);
    t = std::max(0.0f, std::min(1.0f, t));
    return a + ab * t;
}

//============================================================================
// 網格分析
//============================================================================

bool CDTriangleMesh::IsClosed() const {
    for (std::map<CDTriangleEdge, int>::const_iterator it = edges.begin(); 
         it != edges.end(); ++it) {
        if (it->second != 2) return false;
    }
    return true;
}

bool CDTriangleMesh::IsManifold() const {
    for (std::map<CDTriangleEdge, int>::const_iterator it = edges.begin(); 
         it != edges.end(); ++it) {
        if (it->second > 2) return false;
    }
    return true;
}

void CDTriangleMesh::FindBoundaryEdges(std::vector<CDTriangleEdge>& boundary) const {
    boundary.clear();
    for (std::map<CDTriangleEdge, int>::const_iterator it = edges.begin(); 
         it != edges.end(); ++it) {
        if (it->second == 1) {
            boundary.push_back(it->first);
        }
    }
}

int CDTriangleMesh::CountConnectedComponents() {
    std::vector<bool> visited(triangles.size(), false);
    int components = 0;
    
    for (int i = 0; i < (int)triangles.size(); i++) {
        if (visited[i]) continue;
        
        std::queue<int> q;
        q.push(i);
        visited[i] = true;
        components++;
        
        while (!q.empty()) {
            int current = q.front();
            q.pop();
            
            for (int j = 0; j < (int)triangles.size(); j++) {
                if (!visited[j] && SharesEdge(current, j)) {
                    visited[j] = true;
                    q.push(j);
                }
            }
        }
    }
    
    return components;
}

bool CDTriangleMesh::SharesEdge(int tri1, int tri2) const {
    const CDTriangleFace& t1 = triangles[tri1];
    const CDTriangleFace& t2 = triangles[tri2];
    
    int sharedVerts = 0;
    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            if (t1.vertices[i] == t2.vertices[j]) {
                sharedVerts++;
            }
        }
    }
    
    return sharedVerts >= 2;
}

//============================================================================
// 網格操作
//============================================================================

void CDTriangleMesh::FlipNormals() {
    for (size_t i = 0; i < triangles.size(); i++) {
        std::swap(triangles[i].vertices[0], triangles[i].vertices[2]);
        triangles[i].normal *= -1.0f;
    }
    ComputeNormals();
}

void CDTriangleMesh::MergeCloseVertices(float threshold) {
    std::vector<int> mergeMap(vertices.size());
    for (int i = 0; i < (int)vertices.size(); i++) {
        mergeMap[i] = i;
    }
    
    for (int i = 0; i < (int)vertices.size(); i++) {
        for (int j = i + 1; j < (int)vertices.size(); j++) {
            if ((vertices[i].position - vertices[j].position).norm() < threshold) {
                mergeMap[j] = i;
            }
        }
    }
    
    for (size_t i = 0; i < triangles.size(); i++) {
        for (int j = 0; j < 3; j++) {
            triangles[i].vertices[j] = mergeMap[triangles[i].vertices[j]];
        }
    }
    
    UpdateTopology();
    InvalidateMetrics();
    bboxReady = false;
}

void CDTriangleMesh::Subdivide() {
    // TODO: 實作細分演算法（如 Loop subdivision）
}

void CDTriangleMesh::Smooth(float lambda, int iterations) {
    // TODO: 實作 Laplacian 平滑
}

//============================================================================
// 碰撞檢測功能（繼續第二部分）
//============================================================================

bool CDTriangleMesh::CollideWithSphere(const Vec3f& center, float radius,
                                      const Posed& meshPose,
                                      CDCollisionResult& result) {  // ← 注意是 & 不是 *
    FILE* f = fopen("C:/Users/wei/Desktop/collision_detect.txt", "a");
    if (f) {
        fprintf(f, "\n[TRACE] CollideWithSphere() 調用\n");
        fprintf(f, "  中心: (%.3f, %.3f, %.3f), 半徑: %.3f\n", center.x, center.y, center.z, radius);
        fprintf(f, "  網格三角形數: %d, BVH節點數: %d\n", (int)triangles.size(), (int)bvhNodes.size());
        fclose(f);
    }
    
    result.Clear();
    
    // 轉換到網格局部空間
    Posed invPose = meshPose.Inv();
    Vec3f localCenter = invPose * center;
    
    // [DEBUG] BVH 停用 - 強制暴力遍歷所有三角形
    // if (!bvhNodes.empty()) {
    //     BVHCollideWithSphere(0, localCenter, radius, meshPose, result);
    // } else {
        // 暴力遍歷
        for (int i = 0; i < (int)triangles.size(); i++) {
            CDContactPoint cp;
            if (TriangleSphereIntersect(i, localCenter, radius, cp)) {
                cp.point = meshPose * cp.point;
                cp.normal = meshPose.Ori() * cp.normal;  // 法線只旋轉，不平移
                result.contacts.push_back(cp);
                result.maxDepth = std::max<float>(result.maxDepth, cp.depth);
            }
        }
    // }
    
    result.hasCollision = !result.contacts.empty();
    if (result.hasCollision) {
        result.ComputeAverageNormal();
    }
    
    FILE* f2 = fopen("C:/Users/wei/Desktop/collision_detect.txt", "a");
    if (f2) {
        fprintf(f2, "[TRACE] CollideWithSphere() END - Collision: %s, Contacts: %d, MaxDepth: %.3f\n", 
            result.hasCollision ? "YES" : "NO", (int)result.contacts.size(), result.maxDepth);
        fclose(f2);
    }
    
    return result.hasCollision;
}

void CDTriangleMesh::BVHCollideWithSphere(int nodeIndex,
                                          const Vec3f& center, float radius,
                                          const Posed& meshPose,
                                          CDCollisionResult& result) const {
    if (nodeIndex < 0 || nodeIndex >= (int)bvhNodes.size()) return;
    
    const BVHNode& node = bvhNodes[nodeIndex];
    
    if (!BBoxSphereIntersect(node.bboxMin, node.bboxMax, center, radius)) {
        return;
    }
    
    if (node.isLeaf) {
        // ★★★ 修正:遍歷範圍內的所有三角形 ★★★
        for (int i = node.triangleStart; i < node.triangleEnd; i++) {
            CDContactPoint cp;
            if (TriangleSphereIntersect(i, center, radius, cp)) {
                cp.point = meshPose * cp.point;
                cp.normal = meshPose.Ori() * cp.normal;  // 法線只旋轉，不平移
                result.contacts.push_back(cp);
                result.maxDepth = std::max<float>(result.maxDepth, cp.depth);
            }
        }
        return;
    }
    
    if (node.leftChild >= 0) {
        BVHCollideWithSphere(node.leftChild, center, radius, meshPose, result);
    }
    if (node.rightChild >= 0) {
        BVHCollideWithSphere(node.rightChild, center, radius, meshPose, result);
    }
}

bool CDTriangleMesh::TriangleSphereIntersect(int triIndex,
                                             const Vec3f& center, float radius,
                                             CDContactPoint& contact) const {
    const CDTriangleFace& tri = triangles[triIndex];
    
    const Vec3f& v0 = vertices[tri.vertices[0]].position;
    const Vec3f& v1 = vertices[tri.vertices[1]].position;
    const Vec3f& v2 = vertices[tri.vertices[2]].position;
    
    Vec3f closestPt = ClosestPointOnTriangle(center, v0, v1, v2);
    Vec3f diff = center - closestPt;
    float dist = diff.norm();
    
    if (dist < radius) {
        Vec3f contactNormal;
        if (dist > EPSILON) {
            // 從接觸點指向球心 = 正確的推力方向，正反面都適用
            contactNormal = diff / dist;
        } else {
            // 球心剛好在三角形面上，用面法線當推力方向
            contactNormal = tri.normal;
        }
        // 不做 dotProduct 翻轉：diff/dist 本身就是正確的分離方向
        
        contact.point = closestPt;
        contact.depth = radius - dist;
        contact.normal = contactNormal;
        contact.triangleIndex = triIndex;
        return true;
    }
    
    return false;
}

bool CDTriangleMesh::CollideWithCapsule(const Vec3f& p0, const Vec3f& p1, float radius,
                                       const Posed& meshPose,
                                       CDCollisionResult& result) {
    FILE* f = fopen("C:/Users/wei/Desktop/collision_detect.txt", "a");
    if (f) {
        fprintf(f, "\n[TRACE] CollideWithCapsule() 調用\n");
        fprintf(f, "  P0: (%.3f, %.3f, %.3f), P1: (%.3f, %.3f, %.3f), 半徑: %.3f\n", 
            p0.x, p0.y, p0.z, p1.x, p1.y, p1.z, radius);
        fprintf(f, "  網格三角形數: %d, BVH節點數: %d\n", (int)triangles.size(), (int)bvhNodes.size());
        fclose(f);
    }
    // ★★★ 第5層：CollideWithCapsule 被調用 ★★★
    static int callCount = 0;
    
    FILE* debugFile = fopen("C:/Users/wei/Desktop/capsule_collision_debug.txt", callCount == 1 ? "w" : "a");
    if (debugFile) {
        fprintf(debugFile, "\n=== CollideWithCapsule Call #%d ===\n", callCount++);
        fprintf(debugFile, "Capsule (World): p0=(%.3f,%.3f,%.3f) p1=(%.3f,%.3f,%.3f) r=%.3f\n",
            p0.x, p0.y, p0.z, p1.x, p1.y, p1.z, radius);
        fprintf(debugFile, "MeshPose: pos=(%.3f,%.3f,%.3f)\n",
            meshPose.Pos().x, meshPose.Pos().y, meshPose.Pos().z);
        fprintf(debugFile, "Total triangles: %d\n", (int)triangles.size());
        fprintf(debugFile, "Using BVH: %s\n", bvhNodes.empty() ? "NO" : "YES");
    }
    
    result.Clear();
    
    Posed invPose = meshPose.Inv();
    Vec3f localP0 = invPose * p0;
    Vec3f localP1 = invPose * p1;
    
    if (debugFile) {
        fprintf(debugFile, "Capsule (Local): p0=(%.3f,%.3f,%.3f) p1=(%.3f,%.3f,%.3f)\n",
            localP0.x, localP0.y, localP0.z, localP1.x, localP1.y, localP1.z);
        
        // 輸出 BVH 根節點信息
        if (!bvhNodes.empty()) {
            const BVHNode& root = bvhNodes[0];
            fprintf(debugFile, "BVH Root: min=(%.3f,%.3f,%.3f) max=(%.3f,%.3f,%.3f)\n",
                root.bboxMin.x, root.bboxMin.y, root.bboxMin.z,
                root.bboxMax.x, root.bboxMax.y, root.bboxMax.z);
            
            // 計算 Capsule 包圍球
            Vec3f center = (localP0 + localP1) * 0.5f;
            float segmentRadius = (localP1 - localP0).norm() * 0.5f + radius;
            fprintf(debugFile, "Capsule Sphere: center=(%.3f,%.3f,%.3f) radius=%.3f\n",
                center.x, center.y, center.z, segmentRadius);
        }
        
        fclose(debugFile);
    }
    
    // [DEBUG] BVH 停用 - 強制暴力遍歷所有三角形
    // if (!bvhNodes.empty()) {
    //     BVHCollideWithCapsule(0, localP0, localP1, radius, meshPose, result);
    // } else {
        // 2. 這是暴力法 (Brute Force) 的區塊
        
        // ★★★ 在這裡插入這段 Log 代碼 ★★★
        FILE* debugFile2 = fopen("C:/Users/wei/Desktop/capsule_collision_debug.txt", "a");
        if (debugFile2) {
            fprintf(debugFile2, ">>> [BVH DISABLED] Force using Brute Force! Testing all triangles...\n");
            fclose(debugFile2);
        }
        // ★★★★★★★★★★★★★★★★★★★★★★★★★
        
        // ★★★ 循環開始前檢查 ★★★
        FILE* loopStart = fopen("C:/Users/wei/Desktop/collision_detect.txt", "a");
        if (loopStart) {
            fprintf(loopStart, ">>> LOOP START: contacts.size() = %d\n", (int)result.contacts.size());
            fclose(loopStart);
        }
        
        // ★★★ 調試：記錄所有距離 ★★★
        static int distCheckCount = 0;
        FILE* distCheck = nullptr;
        bool shouldLogDist = (distCheckCount < 5);
        if (shouldLogDist) {
            distCheck = fopen("C:/Users/wei/Desktop/all_distances.txt", "a");
            if (distCheck) {
                fprintf(distCheck, "\n=== Distance Check #%d ===\n", distCheckCount);
                fprintf(distCheck, "Capsule radius: %.4f\n", radius);
            }
        }
        
        for (int i = 0; i < (int)triangles.size(); i++) {
            Vec3f closestOnTri, closestOnSeg;
            float dist = TriangleSegmentDistance(i, localP0, localP1, closestOnTri, closestOnSeg);
            
            // 記錄前3個三角形的距離
            if (distCheck && i < 3) {
                fprintf(distCheck, "  Triangle %d: dist=%.4f %s\n", 
                    i, dist, (dist < radius) ? "HIT!" : "miss");
            }
            
            if (dist < radius) {
                // ★★★ 雙面碰撞：與 BVH 路徑保持一致 ★★★
                Vec3f diff = closestOnSeg - closestOnTri;
                Vec3f contactNormal;
                
                if (diff.norm() > EPSILON) {
                    // 有明確的距離向量,使用它作為法線
                    contactNormal = diff / diff.norm();
                } else {
                    // 距離太小,使用三角形法線
                    contactNormal = triangles[i].normal;
                }
                
                // ★★★ 已移除背面碰撞檢查和法線操作，允許所有方向的碰撞 ★★★
                
                CDContactPoint cp;
                cp.point = meshPose * closestOnTri;
                cp.depth = radius - dist;
                cp.normal = meshPose.Ori() * contactNormal;  // 只旋轉,不平移
                cp.triangleIndex = i;
                
                result.contacts.push_back(cp);
                result.maxDepth = std::max<float>(result.maxDepth, cp.depth);
                
                // ★★★ 調試輸出 ★★★
                static int collisionCount = 0;
                if (collisionCount < 10) {
                    FILE* debugFile = fopen("C:/Users/wei/Desktop/collision_detail.txt", collisionCount == 0 ? "w" : "a");
                    if (debugFile) {
                        fprintf(debugFile, "\n=== Collision #%d ===\n", collisionCount);
                        fprintf(debugFile, "Triangle %d\n", i);
                        fprintf(debugFile, "Distance: %.4f, Radius: %.4f\n", dist, radius);
                        fprintf(debugFile, "Contact Normal: (%.3f, %.3f, %.3f)\n", 
                            contactNormal.x, contactNormal.y, contactNormal.z);
                        fprintf(debugFile, "After push_back, contacts.size() = %d\n", (int)result.contacts.size());
                        fclose(debugFile);
                    }
                    collisionCount++;
                }
            }
        }
        
        // ★★★ 關閉距離檢查文件 ★★★
        if (shouldLogDist && distCheck) {
            fprintf(distCheck, "Total triangles checked: %d\n", (int)triangles.size());
            fprintf(distCheck, "Collisions found: %d\n\n", (int)result.contacts.size());
            fclose(distCheck);
            distCheckCount++;
        }
    // } // [DEBUG] BVH 停用 - 結束暴力遍歷區塊
    
    // ★★★ 循環結束後立即檢查 ★★★
    FILE* loopEnd = fopen("C:/Users/wei/Desktop/collision_detect.txt", "a");
    if (loopEnd) {
        fprintf(loopEnd, ">>> LOOP ENDED: contacts.size() = %d, maxDepth = %.4f\n", 
            (int)result.contacts.size(), result.maxDepth);
        fclose(loopEnd);
    }
    
    result.hasCollision = !result.contacts.empty();
    if (result.hasCollision) {
        result.ComputeAverageNormal();
    }
    
    FILE* f2 = fopen("C:/Users/wei/Desktop/collision_detect.txt", "a");
    if (f2) {
        fprintf(f2, "[TRACE] CollideWithCapsule() END - Collision: %s, Contacts: %d, MaxDepth: %.3f\n", 
            result.hasCollision ? "YES" : "NO", (int)result.contacts.size(), result.maxDepth);
        
        // ★★★ 詳細輸出每個接觸點 ★★★
        for (int i = 0; i < (int)result.contacts.size(); i++) {
            const CDContactPoint& cp = result.contacts[i];
            fprintf(f2, "  Contact[%d]: depth=%.4f, normal=(%.3f,%.3f,%.3f), tri=%d\n",
                i, cp.depth, cp.normal.x, cp.normal.y, cp.normal.z, cp.triangleIndex);
        }
        
        fclose(f2);
    }
    
    return result.hasCollision;
}

void CDTriangleMesh::BVHCollideWithCapsule(int nodeIndex,
                                           const Vec3f& p0, const Vec3f& p1, float radius,
                                           const Posed& meshPose,
                                           CDCollisionResult& result) const {
    if (nodeIndex < 0 || nodeIndex >= (int)bvhNodes.size()) return;
    
    const BVHNode& node = bvhNodes[nodeIndex];
    
    // ★★★ 計算 Capsule 的包圍球（只計算一次）★★★
    Vec3f center = (p0 + p1) * 0.5f;
    float segmentRadius = (p1 - p0).norm() * 0.5f + radius;
    
    // ★★★ Debug 輸出 ★★★
    static FILE* bvhDebug = NULL;
    if (!bvhDebug) {
        bvhDebug = fopen("C:/Users/wei/Desktop/bvh_debug.txt", "w");
        if (bvhDebug) {
            fprintf(bvhDebug, "=== BVH Collision Debug ===\n");
            fflush(bvhDebug);
        }
    }
    
    if (bvhDebug) {
        fprintf(bvhDebug, "\nNode %d:\n", nodeIndex);
        fprintf(bvhDebug, "  BBox: min=(%.3f,%.3f,%.3f) max=(%.3f,%.3f,%.3f)\n",
               node.bboxMin.x, node.bboxMin.y, node.bboxMin.z,
               node.bboxMax.x, node.bboxMax.y, node.bboxMax.z);
        fprintf(bvhDebug, "  Capsule center=(%.3f,%.3f,%.3f) radius=%.3f\n",
               center.x, center.y, center.z, segmentRadius);
        
        bool intersects = BBoxSphereIntersect(node.bboxMin, node.bboxMax, center, segmentRadius);
        fprintf(bvhDebug, "  Intersect? %s\n", intersects ? "YES" : "NO");
        
        if (!intersects) {
            // 計算距離
            float distY = 0;
            if (center.y < node.bboxMin.y) {
                distY = node.bboxMin.y - center.y;
            } else if (center.y > node.bboxMax.y) {
                distY = center.y - node.bboxMax.y;
            }
            fprintf(bvhDebug, "  Distance Y: %.4f (capsule top: %.3f, bbox bottom: %.3f)\n",
                   distY, center.y + segmentRadius, node.bboxMin.y);
        }
        
        fflush(bvhDebug);
    }
    // ★★★ Debug 輸出結束 ★★★
    
    // BVH 包圍盒測試
    if (!BBoxSphereIntersect(node.bboxMin, node.bboxMax, center, segmentRadius)) {
        return;  // ← 這裡會被記錄在 debug 中
    }
    
    if (node.isLeaf) {
        // ★★★ 修正:遍歷範圍內的所有三角形 ★★★
        if (bvhDebug) {
            fprintf(bvhDebug, "  >>> LEAF NODE: Testing triangles %d to %d\n",
                   node.triangleStart, node.triangleEnd);
            fflush(bvhDebug);
        }
        
        for (int triIndex = node.triangleStart; triIndex < node.triangleEnd; triIndex++) {
            Vec3f closestOnTri, closestOnSeg;
            float dist = TriangleSegmentDistance(triIndex, p0, p1, 
                                                closestOnTri, closestOnSeg);
            
            if (bvhDebug) {
                fprintf(bvhDebug, "    Triangle %d: dist=%.4f, radius=%.4f, collision=%s\n",
                       triIndex, dist, radius, dist < radius ? "YES" : "NO");
                fflush(bvhDebug);
            }
            
            if (dist < radius) {
                // ★★★ 雙面碰撞：移除正面/背面限制 ★★★
                Vec3f diff = closestOnSeg - closestOnTri;
                Vec3f contactNormal;
                
                if (diff.norm() > EPSILON) {
                    // 有明確的距離向量,使用它作為法線
                    contactNormal = diff / diff.norm();
                } else {
                    // 距離太小,使用三角形法線
                    contactNormal = triangles[triIndex].normal;
                }
                
                // ★★★ 已移除背面碰撞檢查，允許所有方向的碰撞 ★★★
                // 這樣可以確保 mesh 的所有面都能正確檢測碰撞
                
                CDContactPoint cp;
                cp.point = meshPose * closestOnTri;
                cp.depth = radius - dist;
                cp.normal = meshPose.Ori() * contactNormal;  // 只旋轉,不平移
                cp.triangleIndex = triIndex;
                
                result.contacts.push_back(cp);
                result.maxDepth = std::max<float>(result.maxDepth, cp.depth);
                
                if (bvhDebug) {
                    fprintf(bvhDebug, "    >>> CONTACT ADDED! depth=%.4f, normal=(%.3f,%.3f,%.3f)\n", 
                           cp.depth, contactNormal.x, contactNormal.y, contactNormal.z);
                    fflush(bvhDebug);
                }
            }
        }
        return;
    }
    
    // 遞迴檢測子節點
    if (node.leftChild >= 0) {
        BVHCollideWithCapsule(node.leftChild, p0, p1, radius, meshPose, result);
    }
    if (node.rightChild >= 0) {
        BVHCollideWithCapsule(node.rightChild, p0, p1, radius, meshPose, result);
    }
}

float CDTriangleMesh::TriangleSegmentDistance(int triIndex,
                                              const Vec3f& p0, const Vec3f& p1,
                                              Vec3f& closestOnTri,
                                              Vec3f& closestOnSeg) const {
    const CDTriangleFace& tri = triangles[triIndex];
    const Vec3f& v0 = vertices[tri.vertices[0]].position;
    const Vec3f& v1 = vertices[tri.vertices[1]].position;
    const Vec3f& v2 = vertices[tri.vertices[2]].position;
    
    // ★★★ 精確演算法:測試所有可能的最近點組合 ★★★
    float minDist = INFINITY_F;
    
    // 測試1: 線段端點到三角形
    for (int i = 0; i < 2; i++) {
        Vec3f segPt = (i == 0) ? p0 : p1;
        Vec3f triPt = ClosestPointOnTriangle(segPt, v0, v1, v2);
        float dist = (segPt - triPt).norm();
        if (dist < minDist) {
            minDist = dist;
            closestOnSeg = segPt;
            closestOnTri = triPt;
        }
    }
    
    // 測試2: 三角形頂點到線段
    Vec3f triVerts[3] = {v0, v1, v2};
    for (int i = 0; i < 3; i++) {
        Vec3f segPt = ClosestPointOnSegment(triVerts[i], p0, p1);
        float dist = (triVerts[i] - segPt).norm();
        if (dist < minDist) {
            minDist = dist;
            closestOnSeg = segPt;
            closestOnTri = triVerts[i];
        }
    }
    
    // 測試3: 三角形邊緣到線段(邊對邊)
    Vec3f edges[3][2] = {
        {v0, v1}, {v1, v2}, {v2, v0}
    };
    for (int i = 0; i < 3; i++) {
        Vec3f edgePt, segPt;
        float dist = SegmentSegmentDistance(
            edges[i][0], edges[i][1],
            p0, p1,
            edgePt, segPt);
        if (dist < minDist) {
            minDist = dist;
            closestOnSeg = segPt;
            closestOnTri = edgePt;
        }
    }
    
    return minDist;
}

//============================================================================
// 線段-線段最短距離計算(精確幾何演算法)
//============================================================================

float CDTriangleMesh::SegmentSegmentDistance(
    const Vec3f& p1, const Vec3f& q1,
    const Vec3f& p2, const Vec3f& q2,
    Vec3f& c1, Vec3f& c2) const {
    
    Vec3f d1 = q1 - p1;  // 線段1的方向向量
    Vec3f d2 = q2 - p2;  // 線段2的方向向量
    Vec3f r = p1 - p2;   // 兩線段起點的向量
    
    float a = d1 * d1;   // 線段1長度的平方
    float e = d2 * d2;   // 線段2長度的平方
    float f = d2 * r;
    
    float s, t;
    
    // 處理退化情況
    if (a <= EPSILON && e <= EPSILON) {
        // 兩條線段都退化為點
        s = t = 0.0f;
        c1 = p1;
        c2 = p2;
        return (c1 - c2).norm();
    }
    
    if (a <= EPSILON) {
        // 線段1退化為點
        s = 0.0f;
        t = f / e;
        t = std::max(0.0f, std::min(1.0f, t));
    } else {
        float c = d1 * r;
        if (e <= EPSILON) {
            // 線段2退化為點
            t = 0.0f;
            s = std::max(0.0f, std::min(1.0f, -c / a));
        } else {
            // 一般情況:兩條完整線段
            float b = d1 * d2;
            float denom = a * e - b * b;
            
            // 計算線段1上的最近點參數s
            if (denom != 0.0f) {
                s = (b * f - c * e) / denom;
                s = std::max(0.0f, std::min(1.0f, s));
            } else {
                // 線段平行
                s = 0.0f;
            }
            
            // 計算線段2上的最近點參數t
            t = (b * s + f) / e;
            
            // 如果t超出範圍,需要重新計算s
            if (t < 0.0f) {
                t = 0.0f;
                s = std::max(0.0f, std::min(1.0f, -c / a));
            } else if (t > 1.0f) {
                t = 1.0f;
                s = std::max(0.0f, std::min(1.0f, (b - c) / a));
            }
        }
    }
    
    c1 = p1 + d1 * s;
    c2 = p2 + d2 * t;
    return (c1 - c2).norm();
}

bool CDTriangleMesh::CollideWithBox(const Vec3f& boxSize,
                                   const Posed& boxPose,
                                   const Posed& meshPose,
                                   CDCollisionResult& result) {
    FILE* f = fopen("C:/Users/wei/Desktop/collision_detect.txt", "a");
    if (f) {
        fprintf(f, "\n[TRACE] CollideWithBox() 調用\n");
        fprintf(f, "  盒子尺寸: (%.3f, %.3f, %.3f)\n", boxSize.x, boxSize.y, boxSize.z);
        fprintf(f, "  網格三角形數: %d, BVH節點數: %d\n", (int)triangles.size(), (int)bvhNodes.size());
        fclose(f);
    }
    // 簡化實作：測試盒體頂點
    result.Clear();
    
    Vec3f halfSize = boxSize * 0.5f;
    Vec3f corners[8] = {
        Vec3f(-halfSize.x, -halfSize.y, -halfSize.z),
        Vec3f( halfSize.x, -halfSize.y, -halfSize.z),
        Vec3f( halfSize.x,  halfSize.y, -halfSize.z),
        Vec3f(-halfSize.x,  halfSize.y, -halfSize.z),
        Vec3f(-halfSize.x, -halfSize.y,  halfSize.z),
        Vec3f( halfSize.x, -halfSize.y,  halfSize.z),
        Vec3f( halfSize.x,  halfSize.y,  halfSize.z),
        Vec3f(-halfSize.x,  halfSize.y,  halfSize.z)
    };
    
    Posed invMeshPose = meshPose.Inv();
    
    for (int i = 0; i < 8; i++) {
        Vec3f worldCorner = boxPose * corners[i];
        Vec3f localCorner = invMeshPose * worldCorner;
        
        Vec3f closestPt;
        int triIndex = FindClosestTriangle(localCorner, closestPt);
        
        if (triIndex >= 0) {
            Vec3f diff = localCorner - closestPt;
            float dist = diff.norm();
            
            if (dist < boxSize.norm() * 0.1f) {
                CDContactPoint cp;
                cp.point = meshPose * closestPt;
                cp.depth = boxSize.norm() * 0.1f - dist;
                cp.normal = (dist > EPSILON) ? (diff / dist) : triangles[triIndex].normal;
                cp.normal = meshPose * cp.normal;
                cp.triangleIndex = triIndex;
                
                result.contacts.push_back(cp);
                result.maxDepth = std::max<float>(result.maxDepth, cp.depth);
            }
        }
    }
    
    result.hasCollision = !result.contacts.empty();
    if (result.hasCollision) {
        result.ComputeAverageNormal();
    }
    
    return result.hasCollision;
}

bool CDTriangleMesh::CollideWithMesh(const CDTriangleMesh* other,
                                    const Posed& otherPose,
                                    const Posed& meshPose,
                                    CDCollisionResult& result) {
    FILE* f = fopen("C:/Users/wei/Desktop/collision_detect.txt", "a");
    if (f) {
        fprintf(f, "\n[TRACE] CollideWithMesh() 調用\n");
        fprintf(f, "  本網格三角形: %d, BVH節點: %d\n", (int)triangles.size(), (int)bvhNodes.size());
        if (other) {
            fprintf(f, "  對方網格三角形: %d, BVH節點: %d\n", 
                (int)other->triangles.size(), (int)other->bvhNodes.size());
        } else {
            fprintf(f, "  對方網格: NULL\n");
        }
        fclose(f);
    }
    
    result.Clear();
    
    if (!other || other->triangles.empty()) return false;
    
    if (!bvhNodes.empty() && !other->bvhNodes.empty()) {
        BVHCollideWithMesh(0, other, 0, meshPose, otherPose, result);
    } else {
        // 暴力方法
        for (int i = 0; i < (int)triangles.size(); i++) {
            for (int j = 0; j < (int)other->triangles.size(); j++) {
                CDContactPoint cp;
                if (TriangleTriangleIntersect(i, other, j, meshPose, otherPose, cp)) {
                    result.contacts.push_back(cp);
                    result.maxDepth = std::max<float>(result.maxDepth, cp.depth);
                }
            }
        }
    }
    
    result.hasCollision = !result.contacts.empty();
    if (result.hasCollision) {
        result.ComputeAverageNormal();
    }
    
    return result.hasCollision;
}

void CDTriangleMesh::BVHCollideWithMesh(int nodeIndex0, const CDTriangleMesh* other, int nodeIndex1,
                                       const Posed& pose0, const Posed& pose1,
                                       CDCollisionResult& result) const {
    if (nodeIndex0 < 0 || nodeIndex0 >= (int)bvhNodes.size()) return;
    if (nodeIndex1 < 0 || nodeIndex1 >= (int)other->bvhNodes.size()) return;
    
    const BVHNode& node0 = bvhNodes[nodeIndex0];
    const BVHNode& node1 = other->bvhNodes[nodeIndex1];
    
    Vec3f min0 = pose0 * node0.bboxMin;
    Vec3f max0 = pose0 * node0.bboxMax;
    Vec3f min1 = pose1 * node1.bboxMin;
    Vec3f max1 = pose1 * node1.bboxMax;
    
    if (!BBoxBBoxIntersect(min0, max0, min1, max1)) {
        return;
    }
    
    if (node0.isLeaf && node1.isLeaf) {
        // ★★★ 修正:遍歷兩個範圍內的所有三角形 ★★★
        for (int i = node0.triangleStart; i < node0.triangleEnd; i++) {
            for (int j = node1.triangleStart; j < node1.triangleEnd; j++) {
                CDContactPoint cp;
                if (TriangleTriangleIntersect(i, other, j, pose0, pose1, cp)) {
                    result.contacts.push_back(cp);
                        result.maxDepth = std::max<float>(result.maxDepth, cp.depth);
                    }
            }
        }
        return;
    }
    
    if (!node0.isLeaf && (node1.isLeaf || 
        (node0.bboxMax - node0.bboxMin).norm() > (node1.bboxMax - node1.bboxMin).norm())) {
        if (node0.leftChild >= 0) {
            BVHCollideWithMesh(node0.leftChild, other, nodeIndex1, pose0, pose1, result);
        }
        if (node0.rightChild >= 0) {
            BVHCollideWithMesh(node0.rightChild, other, nodeIndex1, pose0, pose1, result);
        }
    } else {
        if (node1.leftChild >= 0) {
            BVHCollideWithMesh(nodeIndex0, other, node1.leftChild, pose0, pose1, result);
        }
        if (node1.rightChild >= 0) {
            BVHCollideWithMesh(nodeIndex0, other, node1.rightChild, pose0, pose1, result);
        }
    }
}

bool CDTriangleMesh::TriangleTriangleIntersect(int tri0, const CDTriangleMesh* mesh1, int tri1,
                                              const Posed& pose0, const Posed& pose1,
                                              CDContactPoint& contact) const {
    // 簡化實作
    const CDTriangleFace& t0 = triangles[tri0];
    const CDTriangleFace& t1 = mesh1->triangles[tri1];
    
    for (int i = 0; i < 3; i++) {
        Vec3f worldVert = pose1 * mesh1->vertices[t1.vertices[i]].position;
        Posed invPose0 = pose0.Inv();
        Vec3f localVert = invPose0 * worldVert;
        
        Vec3f closestPt = ClosestPointOnTriangle(localVert,
                                                vertices[t0.vertices[0]].position,
                                                vertices[t0.vertices[1]].position,
                                                vertices[t0.vertices[2]].position);
        
        float dist = (localVert - closestPt).norm();
        if (dist < 0.01f) {
            contact.point = pose0 * closestPt;
            contact.depth = 0.01f - dist;
            contact.normal = pose0 * t0.normal;
            contact.triangleIndex = tri0;
            return true;
        }
    }
    
    return false;
}

bool CDTriangleMesh::PointPenetration(const Vec3f& p,
                                     const Posed& meshPose,
                                     float& depth,
                                     Vec3f& normal) {
    Posed invPose = meshPose.Inv();
    Vec3f localP = invPose * p;
    
    Vec3f closestPt;
    int triIndex = FindClosestTriangle(localP, closestPt);
    
    if (triIndex < 0) {
        depth = -1.0f;
        return false;
    }
    
    Vec3f diff = localP - closestPt;
    depth = diff.norm();
    
    bool inside = IsInside(localP);
    if (!inside) {
        depth = -depth;
    }
    
    const CDTriangleFace& tri = triangles[triIndex];
    normal = meshPose * tri.normal;
    
    return inside;
}

int CDTriangleMesh::CollideWithPoints(const Vec3f* points, int numPoints,
                                     const Posed& meshPose,
                                     CDCollisionResult& result) {
    result.Clear();
    
    Posed invPose = meshPose.Inv();
    int collisionCount = 0;
    
    for (int i = 0; i < numPoints; i++) {
        Vec3f localP = invPose * points[i];
        
        if (IsInside(localP)) {
            Vec3f closestPt;
            int triIndex = FindClosestTriangle(localP, closestPt);
            
            if (triIndex >= 0) {
                CDContactPoint cp;
                cp.point = meshPose * closestPt;
                
                Vec3f diff = localP - closestPt;
                cp.depth = diff.norm();
                cp.normal = (cp.depth > EPSILON) ? (diff / cp.depth) : triangles[triIndex].normal;
                cp.normal = meshPose * cp.normal;
                cp.triangleIndex = triIndex;
                
                result.contacts.push_back(cp);
                result.maxDepth = std::max<float>(result.maxDepth, cp.depth);
                collisionCount++;
            }
        }
    }
    
    result.hasCollision = (collisionCount > 0);
    if (result.hasCollision) {
        result.ComputeAverageNormal();
    }
    
    return collisionCount;
}

bool CDTriangleMesh::BBoxSphereIntersect(const Vec3f& bboxMin, const Vec3f& bboxMax,
                                        const Vec3f& center, float radius) const {
    float sqDist = 0.0f;
    
    for (int i = 0; i < 3; i++) {
        float v = center[i];
        if (v < bboxMin[i]) sqDist += (bboxMin[i] - v) * (bboxMin[i] - v);
        if (v > bboxMax[i]) sqDist += (v - bboxMax[i]) * (v - bboxMax[i]);
    }
    
    return sqDist <= radius * radius;
}

bool CDTriangleMesh::BBoxBBoxIntersect(const Vec3f& min1, const Vec3f& max1,
                                      const Vec3f& min2, const Vec3f& max2) const {
    return (min1.x <= max2.x && max1.x >= min2.x) &&
           (min1.y <= max2.y && max1.y >= min2.y) &&
           (min1.z <= max2.z && max1.z >= min2.z);
}

//============================================================================
// 輸出與除錯
//============================================================================

Vec3f* CDTriangleMesh::GetVertexPositions() {
    static std::vector<Vec3f> positions;
    positions.resize(vertices.size());
    for (size_t i = 0; i < vertices.size(); i++) {
        positions[i] = vertices[i].position;
    }
    return positions.data();
}

void CDTriangleMesh::Print(std::ostream& os) const {
    PrintHeader(os, false);
    int w = os.width();
    os.width(0);
    
    os << UTPadding(w + 2) << "vertices: " << vertices.size() << std::endl;
    os << UTPadding(w + 2) << "triangles: " << triangles.size() << std::endl;
    os << UTPadding(w + 2) << "closed: " << (IsClosed() ? "yes" : "no") << std::endl;
    os << UTPadding(w + 2) << "manifold: " << (IsManifold() ? "yes" : "no") << std::endl;
    
    os.width(w);
    PrintFooter(os);
}

void CDTriangleMesh::PrintStatistics(std::ostream& os) const {
    os << "=== Triangle Mesh Statistics ===" << std::endl;
    os << "Vertices: " << vertices.size() << std::endl;
    os << "Triangles: " << triangles.size() << std::endl;
    os << "Edges: " << edges.size() << std::endl;
    
    std::vector<CDTriangleEdge> boundary;
    FindBoundaryEdges(boundary);
    os << "Boundary edges: " << boundary.size() << std::endl;
    os << "Is closed: " << (IsClosed() ? "Yes" : "No") << std::endl;
    os << "Is manifold: " << (IsManifold() ? "Yes" : "No") << std::endl;
    
    if (metricsValid) {
        os << "Volume: " << volume << std::endl;
        os << "Center of mass: " << center << std::endl;
    }
}

void CDTriangleMesh::ExportToOBJ(const std::string& filename) const {
    std::ofstream file(filename.c_str());
    if (!file.is_open()) return;
    
    for (size_t i = 0; i < vertices.size(); i++) {
        const Vec3f& v = vertices[i].position;
        file << "v " << v.x << " " << v.y << " " << v.z << std::endl;
    }
    
    for (size_t i = 0; i < vertices.size(); i++) {
        const Vec3f& n = vertices[i].normal;
        file << "vn " << n.x << " " << n.y << " " << n.z << std::endl;
    }
    
    for (size_t i = 0; i < triangles.size(); i++) {
        const CDTriangleFace& tri = triangles[i];
        file << "f " 
             << (tri.vertices[0] + 1) << "//" << (tri.vertices[0] + 1) << " "
             << (tri.vertices[1] + 1) << "//" << (tri.vertices[1] + 1) << " "
             << (tri.vertices[2] + 1) << "//" << (tri.vertices[2] + 1) << std::endl;
    }
    
    file.close();
}

//============================================================================
// 工具函數實作
//============================================================================

CDTriangleMesh* CDTriangleMeshUtil::CreateBox(float width, float height, float depth) {
    CDTriangleMeshDesc desc;
    
    float w = width * 0.5f;
    float h = height * 0.5f;
    float d = depth * 0.5f;
    
    desc.vertices.push_back(Vec3f(-w, -h, -d));
    desc.vertices.push_back(Vec3f( w, -h, -d));
    desc.vertices.push_back(Vec3f( w,  h, -d));
    desc.vertices.push_back(Vec3f(-w,  h, -d));
    desc.vertices.push_back(Vec3f(-w, -h,  d));
    desc.vertices.push_back(Vec3f( w, -h,  d));
    desc.vertices.push_back(Vec3f( w,  h,  d));
    desc.vertices.push_back(Vec3f(-w,  h,  d));
    
    int indices[] = {
        0,1,2, 0,2,3,
        1,5,6, 1,6,2,
        5,4,7, 5,7,6,
        4,0,3, 4,3,7,
        3,2,6, 3,6,7,
        4,5,1, 4,1,0
    };
    
    for (int i = 0; i < 36; i++) {
        desc.indices.push_back(indices[i]);
    }
    
    return new CDTriangleMesh(desc);
}

CDTriangleMesh* CDTriangleMeshUtil::CreateSphere(float radius, int segments) {
    CDTriangleMeshDesc desc;
    
    for (int lat = 0; lat <= segments; lat++) {
        float theta = lat * 3.14159265359f / segments;
        float sinTheta = std::sin(theta);
        float cosTheta = std::cos(theta);
        
        for (int lon = 0; lon <= segments; lon++) {
            float phi = lon * 2 * 3.14159265359f / segments;
            float sinPhi = std::sin(phi);
            float cosPhi = std::cos(phi);
            
            Vec3f v;
            v.x = radius * cosPhi * sinTheta;
            v.y = radius * cosTheta;
            v.z = radius * sinPhi * sinTheta;
            desc.vertices.push_back(v);
        }
    }
    
    for (int lat = 0; lat < segments; lat++) {
        for (int lon = 0; lon < segments; lon++) {
            int first = lat * (segments + 1) + lon;
            int second = first + segments + 1;
            
            desc.indices.push_back(first);
            desc.indices.push_back(second);
            desc.indices.push_back(first + 1);
            
            desc.indices.push_back(second);
            desc.indices.push_back(second + 1);
            desc.indices.push_back(first + 1);
        }
    }
    
    return new CDTriangleMesh(desc);
}

CDTriangleMesh* CDTriangleMeshUtil::CreateCylinder(float radius, float height, int segments) {
    // TODO: 實作圓柱體生成
    return NULL;
}

CDTriangleMesh* CDTriangleMeshUtil::CreateTorus(float majorRadius, float minorRadius, 
                                               int majorSeg, int minorSeg) {
    // TODO: 實作圓環生成
    return NULL;
}

CDTriangleMesh* CDTriangleMeshUtil::LoadFromOBJ(const std::string& filename) {
    // TODO: 實作 OBJ 檔案載入
    return NULL;
}

void CDTriangleMeshUtil::RepairNonManifold(CDTriangleMesh* mesh) {
    // TODO: 實作非流形修復
}

void CDTriangleMeshUtil::FillHoles(CDTriangleMesh* mesh) {
    // TODO: 實作孔洞填補
}

void CDTriangleMeshUtil::RemoveDegenerateTriangles(CDTriangleMesh* mesh) {
    // TODO: 實作退化三角形移除
}

} // namespace Spr