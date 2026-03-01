/*
 * Copyright (c) 2003-2008, Shoichi Hasegawa and Springhead development team 
 * All rights reserved.
 * This software is free software. You can freely use, distribute and modify this 
 * software. Please deal with this software under one of the following licenses: 
 * This license itself, Boost Software License, The MIT License, The BSD License.   
 */
#include <Collision/CDDetectorImp.h>
#include <Collision/CDConvexMesh.h>
#include <Collision/CDBox.h>
#include <Collision/CDSphere.h>
#include <Collision/CDCapsule.h>
#include <Collision/CDTriangleMesh.h>
#include <Foundation/UTQPTimer.h>
#include <cstdio>
#include <cstdarg>

namespace Spr {;

// =========================================================
// ★★★ Debug 系統 ★★★
// =========================================================
static FILE* g_debugFile = NULL;

void OpenDebugFile() {
    if (!g_debugFile) {
        g_debugFile = fopen("C:/Users/wei/Desktop/CDDetectorImp_collision_debug.txt", "w");
        if (g_debugFile) {
            fprintf(g_debugFile, "=== Collision Detection Debug Log Started ===\n");
            fflush(g_debugFile);
        }
    }
}

void LogDebug(const char* format, ...) {
    OpenDebugFile();
    if (g_debugFile) {
        va_list args;
        va_start(args, format);
        vfprintf(g_debugFile, format, args);
        va_end(args);
        fflush(g_debugFile);
    }
}
// =========================================================

const double epsilon = 1e-16;
const double epsilon2 = epsilon*epsilon;

UTQPTimer qpTimerForCollision;
UTLongLong& coltimePhase1 = UTPerformanceMeasureIf::GetInstance("Collision")->Count("P1");
UTLongLong& coltimePhase2 = UTPerformanceMeasureIf::GetInstance("Collision")->Count("P2");
UTLongLong& coltimePhase3 = UTPerformanceMeasureIf::GetInstance("Collision")->Count("P3");
bool bUseContactVolume = true;

int s_methodSW = 0;         //  0=通常,1=加速,2=Gino
int s_accelThreshold = 24;  //  加速適用の頂点数閾値

//衝突判定メソッドのインターフェース
int FindCommonPointInterface(const CDConvex* a, const CDConvex* b,
    const Posed& a2w, const Posed& b2w, const Vec3d& dir, double start, double end,
    Vec3d& normal, Vec3d& pa, Vec3d& pb, double& dist)
{
    int res;
    Vec3d v;
    switch (s_methodSW)
    {
    case 1:
        if (a->GetVtxCount() < s_accelThreshold || b->GetVtxCount() < s_accelThreshold) {
            res = ContFindCommonPoint(a, b, a2w, b2w, dir, start, end, normal, pa, pb, dist);
        }
        else {
            res = ContFindCommonPointAccel(a, b, a2w, b2w, dir, start, end, normal, pa, pb, dist);
        }
        break;
    case 2:
        res = ContFindCommonPointGino(a, b, a2w, b2w, dir, start, end, normal, pa, pb, dist);
        break;
    case 3: 
        assert(0);
        qpTimerForCollision.CountNS();
        res = FindCommonPoint(a, b, a2w, b2w, v, pa, pb);
        if (res >= 1) {
            v.clear();
            CalcEPA(v, a, b, a2w, b2w, pa, pb);
            dist = v.norm();
            normal = v.unit();
        }
        break;
    default:
        res = ContFindCommonPoint(a, b, a2w, b2w, dir, start, end, normal, pa, pb, dist);
        break;
    }
    return res;
}

// ============================================================================
// ★★★ 修正後的 DetectWithTriangleMesh（使用最深點邏輯）★★★
// ============================================================================
bool DetectWithTriangleMesh(CDConvex* shape0, CDConvex* shape1, 
                           const Posed& pose0, const Posed& pose1,
                           CDShapePair* cp) {
    
    CDTriangleMesh* mesh0 = dynamic_cast<CDTriangleMesh*>(shape0);
    CDTriangleMesh* mesh1 = dynamic_cast<CDTriangleMesh*>(shape1);
    
    if (mesh0 && mesh1) {
        return false;
    }
    
    CDTriangleMesh* mesh = mesh0 ? mesh0 : mesh1;
    CDConvex* other = mesh0 ? shape1 : shape0;
    Posed meshPose = mesh0 ? pose0 : pose1;
    Posed otherPose = mesh0 ? pose1 : pose0;
    bool swapped = (mesh == mesh1); 
    
    // ========================================
    // Sphere 碰撞處理
    // ========================================
    CDSphere* sphere = dynamic_cast<CDSphere*>(other);
    if (sphere) {
        LogDebug("  >>> SPHERE detected! radius = %.3f\n", sphere->GetRadius());
        CDCollisionResult result;
        Vec3f center = otherPose.Pos();
        float radius = sphere->GetRadius();
        
        bool collided = mesh->CollideWithSphere(center, radius, meshPose, result);
        
        if (collided && !result.contacts.empty()) {
            // ★★★ 修正：找到穿透最深的接觸點 ★★★
            int deepestIdx = 0;
            float maxDepth = result.contacts[0].depth;
            
            for (int i = 1; i < (int)result.contacts.size(); i++) {
                if (result.contacts[i].depth > maxDepth) {
                    maxDepth = result.contacts[i].depth;
                    deepestIdx = i;
                }
            }
            
            LogDebug("  >>> SPHERE COLLISION! Contacts: %d, Deepest: %d, Depth: %.4f\n", 
                    (int)result.contacts.size(), deepestIdx, maxDepth);
            
            // 使用最深點的數據
            const CDContactPoint& deepest = result.contacts[deepestIdx];
            
            cp->normal = swapped ? -deepest.normal : deepest.normal;
            cp->depth = deepest.depth;
            cp->center = deepest.point;
            cp->commonPoint = deepest.point;
            
            Vec3f contactWorld = deepest.point;
            cp->closestPoint[swapped ? 1 : 0] = meshPose.Inv() * contactWorld;
            cp->closestPoint[swapped ? 0 : 1] = otherPose.Inv() * (contactWorld - deepest.normal * radius);
            
            return true;
        }
        return false;
    }
    
    // ========================================
    // Capsule 碰撞處理
    // ========================================
    CDCapsule* capsule = dynamic_cast<CDCapsule*>(other);
    if (capsule) {
        LogDebug("  >>> CAPSULE detected! L=%.3f, R=%.3f\n", capsule->GetLength(), capsule->GetRadius());
        CDCollisionResult result;
        float halfLen = capsule->GetLength() * 0.5f;
        Vec3f p0_local(0, 0, -halfLen);
        Vec3f p1_local(0, 0,  halfLen);
        Vec3f p0 = otherPose * p0_local;
        Vec3f p1 = otherPose * p1_local;
        float radius = capsule->GetRadius();
        
        bool collided = mesh->CollideWithCapsule(p0, p1, radius, meshPose, result);
        LogDebug("  <<< CollideWithCapsule returned: %d\n", collided);
        
        if (collided && !result.contacts.empty()) {
            // ★★★ 修正：找到穿透最深的接觸點 ★★★
            int deepestIdx = 0;
            float maxDepth = result.contacts[0].depth;
            
            for (int i = 1; i < (int)result.contacts.size(); i++) {
                if (result.contacts[i].depth > maxDepth) {
                    maxDepth = result.contacts[i].depth;
                    deepestIdx = i;
                }
            }
            
            LogDebug("  >>> CAPSULE COLLISION! Contacts: %d, Deepest: %d, Depth: %.4f\n", 
                    (int)result.contacts.size(), deepestIdx, maxDepth);
            
            // 使用最深點的數據
            const CDContactPoint& deepest = result.contacts[deepestIdx];
            
            cp->normal = swapped ? -deepest.normal : deepest.normal;
            cp->depth = deepest.depth;  // ★ PHContactPoint期望正值深度!
            cp->center = deepest.point;
            cp->center -= 0.5f * cp->depth * cp->normal;  // ★ 與GJK相同的center計算
            cp->commonPoint = deepest.point;
            
            Vec3f contactWorld = deepest.point;
            cp->closestPoint[swapped ? 1 : 0] = meshPose.Inv() * contactWorld;
            cp->closestPoint[swapped ? 0 : 1] = otherPose.Inv() * (contactWorld - deepest.normal * radius);
            
            return true;
        } else {
            LogDebug("  <<< Capsule logic executed but NO collision found.\n");
        }
        return false;
    }
    
    // ========================================
    // Box 碰撞處理
    // ========================================
    CDBox* box = dynamic_cast<CDBox*>(other);
    if (box) {
        LogDebug("  >>> BOX detected!\n");
        CDCollisionResult result;
        Vec3f boxSize = box->GetBoxSize();
        bool collided = mesh->CollideWithBox(boxSize, otherPose, meshPose, result);
        
        if (collided && !result.contacts.empty()) {
            // ★★★ 修正：找到穿透最深的接觸點 ★★★
            int deepestIdx = 0;
            float maxDepth = result.contacts[0].depth;
            
            for (int i = 1; i < (int)result.contacts.size(); i++) {
                if (result.contacts[i].depth > maxDepth) {
                    maxDepth = result.contacts[i].depth;
                    deepestIdx = i;
                }
            }
            
            LogDebug("  >>> BOX COLLISION! Contacts: %d, Deepest: %d, Depth: %.4f\n", 
                    (int)result.contacts.size(), deepestIdx, maxDepth);
            
            // 使用最深點的數據
            const CDContactPoint& deepest = result.contacts[deepestIdx];
            
            cp->normal = swapped ? -deepest.normal : deepest.normal;
            cp->depth = deepest.depth;
            cp->center = deepest.point;
            cp->commonPoint = deepest.point;
            
            Vec3f contactWorld = deepest.point;
            cp->closestPoint[swapped ? 1 : 0] = meshPose.Inv() * contactWorld;
            cp->closestPoint[swapped ? 0 : 1] = otherPose.Inv() * contactWorld;
            
            return true;
        }
        return false;
    }
    
    LogDebug("  WARNING: Unknown shape type (Pointer: %p)\n", other);
    return false;
}

// ★★★ CDShapePair::Detect (Debug 版) ★★★
bool CDShapePair::Detect(unsigned ct, const Posed& pose0, const Posed& pose1){
    shapePoseW[0] = pose0;
    shapePoseW[1] = pose1;

    CDTriangleMesh* mesh0 = dynamic_cast<CDTriangleMesh*>(shape[0]);
    CDTriangleMesh* mesh1 = dynamic_cast<CDTriangleMesh*>(shape[1]);
    
    if (mesh0 || mesh1) {
        if (mesh0 && mesh1) {
             // Mesh vs Mesh 暫不支援
        } 
        else {
            // Mesh vs 其他形狀
            bool detected = DetectWithTriangleMesh(shape[0], shape[1], pose0, pose1, this);
            
            if (detected) {
                if (lastContactCount != ct) state = NEW;
                else state = CONTINUE;
                lastContactCount = ct;
                LogDebug(">>> DETECT RETURNS TRUE (Using Deepest Point)\n");
                return true;
            } else {
                LogDebug(">>> Custom Logic returned FALSE. STOPPING GJK (Concave Mode Active).\n");
                state = NONE;
                return false;
            }
        }
    }

    Vec3d sep;
    bool rv = FindCommonPoint(shape[0], shape[1], shapePoseW[0], shapePoseW[1], sep, closestPoint[0], closestPoint[1]);
    if (rv){
        commonPoint = shapePoseW[0] * closestPoint[0];
        if (lastContactCount == unsigned(ct-1))
             state = CONTINUE;
        else state = NEW;
        lastContactCount = ct;
    }else{
        state = NONE;
    }
    return rv;
}

void SaveShape(std::ostream& file, CDShape* a);
CDConvex* LoadShape(std::istream& file, PHSdkIf* sdk);

// =========================================================
// ★★★ 復原遺失的 Contact Analysis 實作 (解決 Linker Error) ★★★
// =========================================================

void CDContactAnalysisFace::Print(std::ostream& os) const {
    os << normal << "*" << dist;
}

Vec3f CDContactAnalysisFace::CommonVtx(int i){
    double dist = dualPlanes[i]->dist;
#ifdef _DEBUG
    if (dist < CD_EPSILON){
        // DSTR << "Error: dist " << dist << std::endl;
    }
#endif
    return Vec3f(dualPlanes[i]->normal / dist);
}

bool CDContactAnalysisFace::CalcDualVtx(Vec3f* base){
    normal = (base[face->vtxs[1]] - base[face->vtxs[0]]) ^ 
        (base[face->vtxs[2]] - base[face->vtxs[0]]);
    normal.unitize();
    dist = normal * base[face->vtxs[0]];

    if (dist < CD_EPSILON) dist = CD_EPSILON;
    if (dist > CD_INFINITE) dist = CD_INFINITE;
    return true;
}

#define CONTACT_ANALYSIS_BUFFER 2000
CDContactAnalysis::VtxBuffer CDContactAnalysis::vtxBuffer(CONTACT_ANALYSIS_BUFFER);
CDContactAnalysis::Vtxs CDContactAnalysis::vtxs(CONTACT_ANALYSIS_BUFFER);
CDQHPlanes<CDContactAnalysisFace> CDContactAnalysis::planes(CONTACT_ANALYSIS_BUFFER);

CDContactAnalysisFace** CDContactAnalysis::FindIntersection(CDShapePair* cp){
    planes.Clear();
    vtxBuffer.clear();
    vtxs.clear();
    if (bUseContactVolume){
        std::vector<Vec3f> normals[2];
        std::vector<float> dists[2];
        isValid = true;
        for(int i=0; i<2; ++i){
            Posed afw = cp->shapePoseW[i];
            afw.Pos() -= cp->commonPoint;
            if (DCAST(CDConvexMesh, cp->shape[i])){
                CDConvexMesh* poly = (CDConvexMesh*) cp->shape[i];
                normals[i].resize(poly->nPlanes);
                dists[i].resize(poly->nPlanes);
                for(int j=0; j<(int)normals[i].size(); ++j){
                    normals[i][j] = afw.Ori() * poly->faces[j].normal;
                    dists[i][j] = normals[i][j] * (afw * poly->base[poly->faces[j].vtxs[0]]);
                }
            } else if (DCAST(CDBox, cp->shape[i])){
                CDBox* box = (CDBox*) cp->shape[i];
                normals[i].resize(6);
                dists[i].resize(6);
                for(int j=0; j<(int)normals[i].size(); ++j){
                    normals[i][j] = afw.Ori() * box->qfaces[j].normal;
                    dists[i][j] = normals[i][j] * (afw * box->base[box->qfaces[j].vtxs[0]]);
                }
            } else {
                isValid = false;
            }
        }
        if (isValid){
            for(int i=0; i<2; ++i){
                for(int j=0; j<(int)normals[i].size(); ++j){
                    if (dists[i][j] < CD_EPSILON) dists[i][j] = CD_EPSILON;
                    if (dists[i][j] > CD_INFINITE) dists[i][j] = CD_INFINITE;
                    CDContactAnalysisFace caf;
                    vtxBuffer.push_back(caf);
                    vtxBuffer.back().id = i;
                    vtxBuffer.back().normal = normals[i][j];
                    vtxBuffer.back().dist = dists[i][j];
                }
            }
            for(VtxBuffer::iterator it=vtxBuffer.begin(); it != vtxBuffer.end(); ++it){
                vtxs.push_back(&*it);
            }
            planes.CreateConvexHull(&*vtxs.begin(), &*vtxs.begin() + vtxs.size());
            for(CDContactAnalysisFace** it = &*vtxs.begin(); it != &*vtxs.begin() + vtxs.size(); ++it){
                (*it)->dualPlanes.clear();
            }
            for(CDQHPlane<CDContactAnalysisFace>* it = planes.begin; it != planes.end; ++it){
                if(it->deleted) continue;
                for(int i=0; i!=3; ++i){
                    it->vtx[i]->dualPlanes.push_back(it);
                }
            }
        }else{
            isValid = false;
        }
    }else{
        isValid = false;
    }
    return planes.vtxBegin;
}

void CDContactAnalysis::IntegrateNormal(CDShapePair* cp){
    cp->iNormal = Vec3d();
    if (isValid){
        for(Vtxs::iterator it = vtxs.begin(); it != vtxs.end(); ++it){
            CDContactAnalysisFace& qhVtx = **it;
            if (qhVtx.NCommonVtx() < 3) continue;
            Vec3f p0 = qhVtx.CommonVtx(0);
            Vec3f p1;
            Vec3f p2 = qhVtx.CommonVtx(1);
            for(unsigned i=2; i<qhVtx.NCommonVtx(); ++i){
                p1 = p2;
                p2 = qhVtx.CommonVtx(i);
                Vec3d n = (p2-p0) ^ (p1-p0);
                if (qhVtx.id==0){
                    cp->iNormal += n;
                }else{
                    cp->iNormal -= n;
                }
            }
        }
    }else{
        CDSphere* sp[2];
        Vec3f center[2];
        for(int i=0; i<2; ++i){
            sp[i] = DCAST(CDSphere, cp->shape[i]);
            if (sp[i]) center[i] = cp->shapePoseW[i].Pos();
        }
        if (sp[0] && sp[1]){
            cp->iNormal = (center[1] - center[0]).unit();
        }else{
            if (sp[0]){
                cp->iNormal = (cp->commonPoint - center[0]).unit();
            }else if (sp[1]){
                cp->iNormal = (center[1] - cp->commonPoint).unit();
            }else{
                cp->iNormal = (cp->shapePoseW[1].Pos() - cp->shapePoseW[0].Pos()).unit();
            }
        }
    }
    if (cp->iNormal.square() < 1e-20){
        cp->iNormal = Vec3f(0,1,0);
    }
    cp->iNormal.unitize();
}

void CDContactAnalysis::CalcNormal(CDShapePair* cp){
    // Triangle mesh：正確的 normal/depth/closestPoint 已由 DetectWithTriangleMesh 設好，
    // 直接跳過 GJK，避免非凸 mesh 的法線被覆寫。
    if (dynamic_cast<CDTriangleMesh*>(cp->shape[0]) || dynamic_cast<CDTriangleMesh*>(cp->shape[1])) {
        return;
    }
    if (cp->state == cp->NEW) {
        IntegrateNormal(cp);
        cp->normal = cp->iNormal;
        cp->depth = 1e-2;
    }
    int res = FindCommonPointInterface(cp->shape[0], cp->shape[1], cp->shapePoseW[0], cp->shapePoseW[1], 
        -cp->normal, -DBL_MAX, 0, cp->normal, cp->closestPoint[0], cp->closestPoint[1], cp->depth);
    cp->depth *= -1;
    cp->center = cp->shapePoseW[0] * cp->closestPoint[0];
    cp->center -= 0.5f*cp->depth*cp->normal;
}

// =========================================================
// 其他標準實作
// =========================================================

void CDShapePair::CalcNormal(){
    // Triangle mesh 的 normal/depth 已由 DetectWithTriangleMesh 正確計算，
    // 跳過 GJK CalcNormal 以避免非凸 mesh 被 GJK 算出錯誤的法線覆寫。
    if (dynamic_cast<CDTriangleMesh*>(shape[0]) || dynamic_cast<CDTriangleMesh*>(shape[1])) {
        // DetectWithTriangleMesh 已設好 normal, depth, center, closestPoint
        return;
    }
    Vec3d delta = normal * 0.005;
    Posed p0 = shapePoseW[0];
    p0.Pos() += delta;
    Posed p1 = shapePoseW[1];
    p1.Pos() -= delta;
    Vec3d v;
    FindClosestPoints(shape[0], shape[1], p0, p1, v, closestPoint[0], closestPoint[1]);
    normal = closestPoint[1] - closestPoint[0];
    normal.unitize();
    depth = (GetClosestPointOnWorld(1) - GetClosestPointOnWorld(0)).norm();
    center = (GetClosestPointOnWorld(0) + GetClosestPointOnWorld(1)) * 0.5;
}

bool CDShapePair::ContDetect(unsigned ct, const Posed& pose0, const Posed& pose1, const Vec3d& delta0, const Vec3d& delta1, double dt){
    shapePoseW[0] = pose0;
    shapePoseW[1] = pose1;
    Vec3d delta = delta1 - delta0;
    
    // ★★★ 完全禁用 GJK (連續碰撞檢測) ★★★
    // 透過直接返回 Detect()，我們強制讓所有形狀（包含 Mesh 和 Convex）
    // 都使用離散碰撞檢測邏輯。這樣可以避免 GJK 將凹面 Mesh 視為 Convex 的問題。
    return Detect(ct, pose0, pose1);

    /* 原本的 GJK 邏輯已被繞過
    if (delta.square() < 1e-20) return Detect(ct, pose0, pose1);
    Vec3d dir = delta;
    dir.unitize();
    double len = delta.norm();

    Posed a2w = pose0;
    a2w.Pos() -= delta0;
    Vec3d normal_;
    Vec3d pa, pb;
    double dist;
#if 0
    int res = ContFindCommonPointGinoPrec(shape[0], shape[1], a2w, pose1, dir, 0, len, normal_, pa, pb, dist);
#else
    int res = ContFindCommonPoint(shape[0], shape[1], a2w, pose1, dir, 0, len, normal_, pa, pb, dist);
#endif
    if (res != 1){
        state = NONE;
        return false;
    }
    closestPoint[0] = pa;
    closestPoint[1] = pb;

    if (lastContactCount != ct){
        state = NEW;
        normal = normal_;
        commonPoint = shapePoseW[0] * closestPoint[0];
        CalcNormal();
    }else{
        state = CONTINUE;
    }
    lastContactCount = ct;
    return true;
    */
}

#define ABS(x) ((x)>0 ? (x) : -(x))
bool FASTCALL BBoxIntersection(Posed poseA, Vec3f centerA, Vec3f extentA,
                       Posed poseB, Vec3f centerB, Vec3f extentB){ 
    Matrix3f postureA, postureB;
    poseA.Ori().ToMatrix(postureA);
    poseB.Ori().ToMatrix(postureB);

    Vec3f kD = postureA*centerA - postureB*centerB;
    float aafC[3][3];
    float aafAbsC[3][3];
    float afAD[3];
    float fR0, fR1, fR;
    float fR01;
    
    // axis C0+t*A0
    aafC[0][0] = postureA.Ex()*(postureB.Ex());
    aafC[0][1] = postureA.Ex()*(postureB.Ey());
    aafC[0][2] = postureA.Ex()*(postureB.Ez());
    afAD[0] = postureA.Ex()*(kD);
    aafAbsC[0][0] = ABS(aafC[0][0]);
    aafAbsC[0][1] = ABS(aafC[0][1]);
    aafAbsC[0][2] = ABS(aafC[0][2]);
    fR = ABS(afAD[0]);
    fR1 = extentB[0]*aafAbsC[0][0]+extentB[1]*aafAbsC[0][1]+extentB[2]*aafAbsC[0][2];
    fR01 = extentA[0] + fR1;
    if ( fR > fR01 ) return false;

    // axis C0+t*A1
    aafC[1][0] = postureA.Ey()*(postureB.Ex());
    aafC[1][1] = postureA.Ey()*(postureB.Ey());
    aafC[1][2] = postureA.Ey()*(postureB.Ez());
    afAD[1] = postureA.Ey()*(kD);
    aafAbsC[1][0] = ABS(aafC[1][0]);
    aafAbsC[1][1] = ABS(aafC[1][1]);
    aafAbsC[1][2] = ABS(aafC[1][2]);
    fR = ABS(afAD[1]);
    fR1 = extentB[0]*aafAbsC[1][0]+extentB[1]*aafAbsC[1][1]+extentB[2]*aafAbsC[1][2];
    fR01 = extentA[1] + fR1;
    if ( fR > fR01 ) return false;

    // axis C0+t*A2
    aafC[2][0] = postureA.Ez()*(postureB.Ex());
    aafC[2][1] = postureA.Ez()*(postureB.Ey());
    aafC[2][2] = postureA.Ez()*(postureB.Ez());
    afAD[2] = postureA.Ez()*(kD);
    aafAbsC[2][0] = ABS(aafC[2][0]);
    aafAbsC[2][1] = ABS(aafC[2][1]);
    aafAbsC[2][2] = ABS(aafC[2][2]);
    fR = ABS(afAD[2]);
    fR1 = extentB[0]*aafAbsC[2][0]+extentB[1]*aafAbsC[2][1]+extentB[2]*aafAbsC[2][2];
    fR01 = extentA[2] + fR1;
    if ( fR > fR01 ) return false;

    // axis C0+t*B0
    fR = ABS(postureB.Ex()*(kD));
    fR0 = extentA[0]*aafAbsC[0][0]+extentA[1]*aafAbsC[1][0]+extentA[2]*aafAbsC[2][0];
    fR01 = fR0 + extentB[0];
    if ( fR > fR01 ) return false;

    // axis C0+t*B1
    fR = ABS(postureB.Ey()*(kD));
    fR0 = extentA[0]*aafAbsC[0][1]+extentA[1]*aafAbsC[1][1]+extentA[2]*aafAbsC[2][1];
    fR01 = fR0 + extentB[1];
    if ( fR > fR01 ) return false;

    // axis C0+t*B2
    fR = ABS(postureB.Ez()*(kD));
    fR0 = extentA[0]*aafAbsC[0][2]+extentA[1]*aafAbsC[1][2]+extentA[2]*aafAbsC[2][2];
    fR01 = fR0 + extentB[2];
    if ( fR > fR01 ) return false;

    return true;
}

} // namespace Spr