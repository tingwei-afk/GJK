/*
 *  Copyright (c) 2003-2008, Shoichi Hasegawa and Springhead development team 
 *  All rights reserved.
 *  This software is free software. You can freely use, distribute and modify this 
 *  software. Please deal with this software under one of the following licenses: 
 *  This license itself, Boost Software License, The MIT License, The BSD License.   
 */
#ifndef CDTRIANGLEMESH_H
#define CDTRIANGLEMESH_H

#include <Foundation/Object.h>
#include <Collision/CDConvex.h>
#include <Collision/SprCDShape.h>
#include <vector>
#include <map>
#include <set>

namespace Spr{

//============================================================================
// 輔助結構
//============================================================================

/** 三角形邊結構 */
struct CDTriangleEdge {
    int v0, v1;
    
    // 預設建構函式（SWIG 需要）
    CDTriangleEdge() : v0(-1), v1(-1) {}
    
    // 帶參數的建構函式
    CDTriangleEdge(int a, int b) {
        v0 = (a < b) ? a : b;
        v1 = (a < b) ? b : a;
    }
    
    bool operator<(const CDTriangleEdge& other) const {
        if (v0 != other.v0) return v0 < other.v0;
        return v1 < other.v1;
    }
};

/** 三角形面結構 */
struct CDTriangleFace {
    int vertices[3];        ///< 頂點索引
    Vec3f normal;           ///< 面法線
    Vec3f centroid;         ///< 質心
    float area;             ///< 面積
    
    CDTriangleFace() : area(0.0f) {
        vertices[0] = vertices[1] = vertices[2] = -1;
    }
};

/** 頂點結構 */
struct CDTriangleMeshVertex {
    Vec3f position;                     ///< 位置
    Vec3f normal;                       ///< 法線
    std::vector<int> adjacentFaces;     ///< 相鄰面
    std::vector<int> adjacentVerts;     ///< 相鄰頂點
};

/** 三角網格描述符 */
// struct CDTriangleMeshDesc {
//     std::vector<Vec3f> vertices;    ///< 頂點座標
//     std::vector<int> indices;       ///< 三角形索引 (每3個一組)
//     bool autoComputeNormals;        ///< 是否自動計算法線
    
//     CDTriangleMeshDesc() : autoComputeNormals(true) {}
// };

/** 碰撞接觸點結構 */
struct CDContactPoint {
    Vec3f point;            ///< 接觸點位置
    Vec3f normal;           ///< 接觸法線
    float depth;            ///< 穿透深度
    int triangleIndex;      ///< 相關三角形索引
    
    CDContactPoint() : depth(0.0f), triangleIndex(-1) {}
};

/** 碰撞結果結構 */
struct CDCollisionResult {
    bool hasCollision;                      ///< 是否發生碰撞
    std::vector<CDContactPoint> contacts;   ///< 接觸點列表
    Vec3f averageNormal;                    ///< 平均接觸法線
    float maxDepth;                         ///< 最大穿透深度
    
    CDCollisionResult() : hasCollision(false), maxDepth(0.0f) {}
    
    void Clear() {
        hasCollision = false;
        contacts.clear();
        averageNormal = Vec3f();
        maxDepth = 0.0f;
    }
    
    void ComputeAverageNormal();
};

//============================================================================
// 主類別：三角網格（支援凹面）
//============================================================================

/**	任意拓撲的三角網格
    可處理凹面、多連通分量等複雜幾何
    包含完整的碰撞檢測功能
 */
class CDTriangleMesh : public CDConvex {
public:
    SPR_OBJECTDEF(CDTriangleMesh);
    
    //========================================================================
    // BVH 加速結構
    //========================================================================
    struct BVHNode {
        Vec3f bboxMin, bboxMax;
        int triangleStart;    // 三角形範圍起始索引
        int triangleEnd;      // 三角形範圍結束索引(不包含)
        int leftChild, rightChild;
        bool isLeaf;
        
        BVHNode() : triangleStart(-1), triangleEnd(-1), leftChild(-1), rightChild(-1), isLeaf(false) {}
    };
    
protected:
    //========================================================================
    // 內部資料
    //========================================================================
    std::vector<CDTriangleMeshVertex> vertices;
    std::vector<CDTriangleFace> triangles;
    std::map<CDTriangleEdge, int> edges;
    std::vector<BVHNode> bvhNodes;
    
    /// 探索開始頂點（Support 用）
    mutable int curPos;
    
    /// 幾何屬性快取有效標記
    bool metricsValid;
    
public:
    //========================================================================
    // 建構與初始化
    //========================================================================
    CDTriangleMesh();
    CDTriangleMesh(const CDTriangleMeshDesc& desc);
    virtual ~CDTriangleMesh();
    
    //========================================================================
    // CDShape 必要的虛擬函數實作
    //========================================================================
    virtual float    CalcVolume();
    virtual Vec3f    CalcCenterOfMass();
    virtual Matrix3f CalcMomentOfInertia();
    virtual void     CalcMetrics();
    virtual bool     IsInside(const Vec3f& p);
    virtual int      LineIntersect(const Vec3f& origin, const Vec3f& dir, 
                                   Vec3f* result, float* offset);
    
    //========================================================================
    // CDConvex 必要的虛擬函數實作
    //========================================================================
    virtual int Support(Vec3f& w, const Vec3f& v) const;
    virtual bool FindCutRing(CDCutRing& r, const Posed& toW);
    virtual std::vector<int>& FindNeighbors(int vtx);
    virtual Vec3f* GetBase() { return vertices.empty() ? NULL : &vertices[0].position; }
    virtual int GetVtxCount() const { return (int)vertices.size(); }
    
    // 計算包圍盒（覆寫 CDShape::CalcBBox，讓廣相能正確使用非凸網格的 AABB）
    virtual void CalcBBox(Vec3f& bbmin, Vec3f& bbmax, const Posed& pose);
    
    //========================================================================
    // 描述符介面
    //========================================================================
    virtual bool GetDesc(void* desc) const;
    virtual void SetDesc(const void* desc);
    virtual size_t GetDescSize() const { return sizeof(CDTriangleMeshDesc); }
    
    //========================================================================
    // 網格建構與更新
    //========================================================================
    void BuildFromDesc(const CDTriangleMeshDesc& desc);
    void UpdateTopology();
    void ComputeNormals();
    void BuildBVH();
    
    //========================================================================
    // 幾何查詢
    //========================================================================
    Vec3f ClosestPoint(const Vec3f& p) const;
    int FindClosestTriangle(const Vec3f& p, Vec3f& closestPt) const;
    
    //========================================================================
    // 網格分析
    //========================================================================
    bool IsClosed() const;
    bool IsManifold() const;
    int CountConnectedComponents();
    void FindBoundaryEdges(std::vector<CDTriangleEdge>& boundary) const;
    
    //========================================================================
    // 網格操作
    //========================================================================
    void FlipNormals();
    void MergeCloseVertices(float threshold = 1e-6f);
    void Subdivide();
    void Smooth(float lambda = 0.5f, int iterations = 1);
    
    //========================================================================
    // 碰撞檢測功能
    //========================================================================
    
    /** 與球體碰撞檢測
        @param center       球心位置（世界座標）
        @param radius       球半徑
        @param meshPose     網格姿態（世界座標）
        @param result       碰撞結果輸出
        @return 是否發生碰撞
     */
    bool CollideWithSphere(const Vec3f& center, float radius,
                          const Posed& meshPose,
                          CDCollisionResult& result);
    
    /** 與膠囊碰撞檢測
        @param p0, p1       膠囊兩端中心點
        @param radius       膠囊半徑
        @param meshPose     網格姿態
        @param result       碰撞結果
        @return 是否發生碰撞
     */
    bool CollideWithCapsule(const Vec3f& p0, const Vec3f& p1, float radius,
                           const Posed& meshPose,
                           CDCollisionResult& result);
    
    /** 與盒體碰撞檢測
        @param boxSize      盒體尺寸
        @param boxPose      盒體姿態
        @param meshPose     網格姿態
        @param result       碰撞結果
        @return 是否發生碰撞
     */
    bool CollideWithBox(const Vec3f& boxSize,
                       const Posed& boxPose,
                       const Posed& meshPose,
                       CDCollisionResult& result);
    
    /** 與另一個三角網格碰撞檢測
        @param other        另一個網格
        @param otherPose    另一個網格的姿態
        @param meshPose     本網格姿態
        @param result       碰撞結果
        @return 是否發生碰撞
     */
    bool CollideWithMesh(const CDTriangleMesh* other,
                        const Posed& otherPose,
                        const Posed& meshPose,
                        CDCollisionResult& result);
    
    /** 點穿透測試
        @param p            測試點（世界座標）
        @param meshPose     網格姿態
        @param depth        輸出穿透深度（負值表示在外部）
        @param normal       輸出最近表面法線
        @return 點是否在內部
     */
    bool PointPenetration(const Vec3f& p,
                         const Posed& meshPose,
                         float& depth,
                         Vec3f& normal);
    
    /** 與點雲碰撞檢測（用於粒子系統等）
        @param points       點陣列
        @param numPoints    點數量
        @param meshPose     網格姿態
        @param result       碰撞結果
        @return 碰撞的點數量
     */
    int CollideWithPoints(const Vec3f* points, int numPoints,
                         const Posed& meshPose,
                         CDCollisionResult& result);
    
    //========================================================================
    // 存取介面
    //========================================================================
    int GetTriangleCount() const { return (int)triangles.size(); }
    int GetVertexCount() const { return GetVtxCount(); }
    const CDTriangleMeshVertex& GetVertex(int i) const { return vertices[i]; }
    const CDTriangleFace& GetTriangle(int i) const { return triangles[i]; }
    Vec3f* GetVertexPositions();
    
    //========================================================================
    // 除錯與輸出
    //========================================================================
    virtual void Print(std::ostream& os) const;
    void PrintStatistics(std::ostream& os) const;
    void ExportToOBJ(const std::string& filename) const;
    
protected:
    //========================================================================
    // 內部輔助函數
    //========================================================================
    void InvalidateMetrics() { metricsValid = false; }
    void ComputeTriangleProperties(CDTriangleFace& tri);
    
    int BuildBVHRecursive(int start, int end, int depth);
    bool IntersectBVH(const Vec3f& origin, const Vec3f& dir, int nodeIndex,
                      Vec3f* result, float* offset, int& hitCount) const;
    bool RayTriangleIntersect(const Vec3f& origin, const Vec3f& dir, 
                              int triIndex, Vec3f& hitPoint, float& t) const;
    
    float SignedVolumeOfTriangle(const Vec3f& p1, const Vec3f& p2, const Vec3f& p3) const;
    
    void AddEdge(int v0, int v1, int faceIndex);
    bool SharesEdge(int tri1, int tri2) const;
    
    //========================================================================
    // 碰撞檢測內部函數
    //========================================================================
    bool TriangleSphereIntersect(int triIndex, const Vec3f& center, float radius,
                                CDContactPoint& contact) const;
    
    Vec3f ClosestPointOnTriangle(const Vec3f& p,
                                const Vec3f& a, const Vec3f& b, const Vec3f& c) const;
    
    Vec3f ClosestPointOnSegment(const Vec3f& p,
                               const Vec3f& a, const Vec3f& b) const;
    
    float TriangleSegmentDistance(int triIndex,
                                 const Vec3f& p0, const Vec3f& p1,
                                 Vec3f& closestOnTri,
                                 Vec3f& closestOnSeg) const;
    
    float SegmentSegmentDistance(const Vec3f& p1, const Vec3f& q1,
                                const Vec3f& p2, const Vec3f& q2,
                                Vec3f& c1, Vec3f& c2) const;
    
    bool TriangleTriangleIntersect(int tri0, const CDTriangleMesh* mesh1, int tri1,
                                  const Posed& pose0, const Posed& pose1,
                                  CDContactPoint& contact) const;
    
    bool BBoxSphereIntersect(const Vec3f& bboxMin, const Vec3f& bboxMax,
                            const Vec3f& center, float radius) const;
    
    bool BBoxBBoxIntersect(const Vec3f& min1, const Vec3f& max1,
                          const Vec3f& min2, const Vec3f& max2) const;
    
    void BVHCollideWithSphere(int nodeIndex, const Vec3f& center, float radius,
                             const Posed& meshPose, CDCollisionResult& result) const;
    
    void BVHCollideWithCapsule(int nodeIndex, const Vec3f& p0, const Vec3f& p1, float radius,
                              const Posed& meshPose, CDCollisionResult& result) const;
    
    void BVHCollideWithMesh(int nodeIndex0, const CDTriangleMesh* other, int nodeIndex1,
                           const Posed& pose0, const Posed& pose1,
                           CDCollisionResult& result) const;
};

//============================================================================
// 工具類別
//============================================================================

class CDTriangleMeshUtil {
public:
    /// 建立基本形狀
    static CDTriangleMesh* CreateBox(float width, float height, float depth);
    static CDTriangleMesh* CreateSphere(float radius, int segments = 16);
    static CDTriangleMesh* CreateCylinder(float radius, float height, int segments = 16);
    static CDTriangleMesh* CreateTorus(float majorRadius, float minorRadius, 
                                      int majorSeg = 16, int minorSeg = 8);
    
    /// 從文件載入
    static CDTriangleMesh* LoadFromOBJ(const std::string& filename);
    
    /// 網格修復
    static void RepairNonManifold(CDTriangleMesh* mesh);
    static void FillHoles(CDTriangleMesh* mesh);
    static void RemoveDegenerateTriangles(CDTriangleMesh* mesh);
};

}	// namespace Spr

#endif // CDTRIANGLEMESH_H