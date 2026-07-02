#include <iostream>
#include <vector>
#include <string>
#include <fstream>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <array>
#include <filesystem>

// OSG
#include <osgDB/ReadFile>
#include <osgDB/WriteFile>
#include <osgDB/FileNameUtils>
#include <osg/PagedLOD>
#include <osg/Geometry>
#include <osg/Texture2D>
#include <osg/MatrixTransform>
#include <osg/PositionAttitudeTransform>
#include <osg/NodeVisitor>
#include <osg/ComputeBoundsVisitor>
#include <osgUtil/SmoothingVisitor>

// GDAL
#include <gdal_priv.h>
#include <ogr_spatialref.h>

// JSON
#include <nlohmann/json.hpp>

using json = nlohmann::json;
namespace fs = std::filesystem;

// ============================================================
//  Coordinate system globals
// ============================================================
constexpr double PI = 3.14159265358979323846;
constexpr double DEG2RAD = PI / 180.0;
constexpr double RAD2DEG = 180.0 / PI;
constexpr double WGS84_A  = 6378137.0;
constexpr double WGS84_F  = 1.0 / 298.257222101;
constexpr double WGS84_E2 = 2.0 * WGS84_F - WGS84_F * WGS84_F;

// WGS84 origin (computed from metadata.xml via GDAL)
static double g_OriginLon    = 0.0;
static double g_OriginLat    = 0.0;
static double g_OriginHeight = 0.0;
// Projected origin (from SRSOrigin in metadata.xml)
static double g_OriginProjX  = 0.0;
static double g_OriginProjY  = 0.0;
static double g_OriginProjZ  = 0.0;

static std::string outputDir_tmp;
static int g_processedFileCount = 0;

// ============================================================
//  Coordinate conversion functions
// ============================================================

static void wgs84_to_ecef(double lon_deg, double lat_deg, double height,
                          double& x, double& y, double& z) {
    double lat = lat_deg * DEG2RAD, lon = lon_deg * DEG2RAD;
    double sinLat = sin(lat), cosLat = cos(lat);
    double N = WGS84_A / sqrt(1.0 - WGS84_E2 * sinLat * sinLat);
    x = (N + height) * cosLat * cos(lon);
    y = (N + height) * cosLat * sin(lon);
    z = ((1.0 - WGS84_E2) * N + height) * sinLat;
}

static void ecef_to_enu(double px, double py, double pz,
                        double ox, double oy, double oz,
                        double olon_deg, double olat_deg,
                        double& e, double& n, double& u) {
    double dx = px - ox, dy = py - oy, dz = pz - oz;
    double sinLon = sin(olon_deg * DEG2RAD), cosLon = cos(olon_deg * DEG2RAD);
    double sinLat = sin(olat_deg * DEG2RAD), cosLat = cos(olat_deg * DEG2RAD);
    e = -sinLon * dx + cosLon * dy;
    n = -sinLat * cosLon * dx - sinLat * sinLon * dy + cosLat * dz;
    u =  cosLat * cosLon * dx + cosLat * sinLon * dy + sinLat * dz;
}

// Build ENU->ECEF column-major 4x4 matrix for tileset.json root.transform
static std::array<double, 16> build_enu_to_ecef_matrix() {
    double sinLon = sin(g_OriginLon * DEG2RAD), cosLon = cos(g_OriginLon * DEG2RAD);
    double sinLat = sin(g_OriginLat * DEG2RAD), cosLat = cos(g_OriginLat * DEG2RAD);
    double ox, oy, oz;
    wgs84_to_ecef(g_OriginLon, g_OriginLat, g_OriginHeight, ox, oy, oz);
    return {
        -sinLon,           cosLon,           0.0,     0.0,
        -sinLat * cosLon, -sinLat * sinLon,  cosLat,  0.0,
         cosLat * cosLon,  cosLat * sinLon,  sinLat,  0.0,
         ox,               oy,               oz,      1.0
    };
}

// Projected coords -> ENU local coords (Z-up preserved, gltfUpAxis="Z")
// For Transverse Mercator: X~East, Y~North, Z~Up
// Linear approximation is accurate enough for city-scale areas
static void proj_to_enu_local(double proj_x, double proj_y, double proj_z,
                               double& ex, double& ey, double& ez) {
    ex = proj_x - g_OriginProjX;   // East
    ey = proj_y - g_OriginProjY;   // North
    ez = proj_z - g_OriginProjZ;   // Up
}

// ============================================================
//  Parse metadata.xml and initialize coordinate origin via GDAL
// ============================================================

// Decode XML entities (&quot; &amp; &lt; &gt; &apos;)
static std::string unescape_xml(std::string s) {
    for (size_t pos = 0; (pos = s.find('&', pos)) != std::string::npos; ) {
        if (s.compare(pos, 6, "&quot;") == 0)  { s.replace(pos, 6, "\""); pos++; }
        else if (s.compare(pos, 5, "&amp;") == 0)  { s.replace(pos, 5, "&"); pos++; }
        else if (s.compare(pos, 4, "&lt;") == 0)   { s.replace(pos, 4, "<"); pos++; }
        else if (s.compare(pos, 4, "&gt;") == 0)   { s.replace(pos, 4, ">"); pos++; }
        else if (s.compare(pos, 6, "&apos;") == 0) { s.replace(pos, 6, "'"); pos++; }
        else { pos++; }
    }
    return s;
}

static bool parse_metadata_and_init_origin(const std::string& metadata_path) {
    // 1. Read file
    std::ifstream f(metadata_path);
    if (!f.is_open()) {
        std::cerr << "[ERROR] Cannot open " << metadata_path << std::endl;
        return false;
    }
    std::string xml((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    f.close();

    // 2. Extract SRS and SRSOrigin tag contents
    auto extract_tag = [&](const std::string& tag) -> std::string {
        size_t open  = xml.find("<" + tag + ">");
        size_t close = xml.find("</" + tag + ">");
        if (open == std::string::npos || close == std::string::npos) return "";
        open += tag.length() + 2;
        if (open > close) return "";
        return xml.substr(open, close - open);
    };

    std::string wkt        = extract_tag("SRS");
    std::string origin_str = extract_tag("SRSOrigin");

    std::cout << "[metadata] SRS (raw len=" << wkt.length() << ")" << std::endl;
    std::cout << "[metadata] SRSOrigin: " << origin_str << std::endl;

    if (wkt.empty() || origin_str.empty()) {
        std::cerr << "[ERROR] SRS or SRSOrigin not found in metadata.xml" << std::endl;
        return false;
    }

    // KEY: unescape XML entities in WKT (GDAL needs real double-quotes)
    wkt = unescape_xml(wkt);
    std::cout << "[metadata] SRS (unescaped): " << wkt.substr(0, 80) << "..." << std::endl;

    // 3. Parse SRSOrigin: "802000.00000,390000.00000,0.00000"
    double ox = 0, oy = 0, oz = 0;
    if (sscanf(origin_str.c_str(), "%lf,%lf,%lf", &ox, &oy, &oz) < 2) {
        std::cerr << "[ERROR] Cannot parse SRSOrigin: " << origin_str << std::endl;
        return false;
    }
    g_OriginProjX = ox;
    g_OriginProjY = oy;
    g_OriginProjZ = oz;

    // 4. Convert projected origin to WGS84 via GDAL
    OGRSpatialReference srcSRS, dstSRS;
    OGRErr err = srcSRS.importFromWkt(wkt.c_str());
    if (err != OGRERR_NONE) {
        std::cerr << "[ERROR] GDAL importFromWkt failed, err=" << err << std::endl;
        std::cerr << "[ERROR] WKT preview: " << wkt.substr(0, 200) << std::endl;
        return false;
    }
    srcSRS.SetAxisMappingStrategy(OAMS_TRADITIONAL_GIS_ORDER);

    err = dstSRS.importFromEPSG(4326);
    if (err != OGRERR_NONE) {
        std::cerr << "[ERROR] GDAL EPSG:4326 failed, err=" << err << std::endl;
        return false;
    }
    dstSRS.SetAxisMappingStrategy(OAMS_TRADITIONAL_GIS_ORDER);

    OGRCoordinateTransformation* ct =
        OGRCreateCoordinateTransformation(&srcSRS, &dstSRS);
    if (!ct) {
        std::cerr << "[ERROR] Cannot create coordinate transformation" << std::endl;
        return false;
    }

    double lon = ox, lat = oy, h = oz;
    if (!ct->Transform(1, &lon, &lat, &h)) {
        std::cerr << "[ERROR] Coordinate transformation failed" << std::endl;
        OGRCoordinateTransformation::DestroyCT(ct);
        return false;
    }
    OGRCoordinateTransformation::DestroyCT(ct);

    g_OriginLon    = lon;
    g_OriginLat    = lat;
    g_OriginHeight = h;

    std::cout << "[coord] Projected origin (" << ox << ", " << oy << ", " << oz << ")" << std::endl;
    std::cout << "[coord] => WGS84 (lon=" << lon << ", lat=" << lat << ", h=" << h << ")" << std::endl;

    return true;
}

// ============================================================
//  3D Tiles tree node
// ============================================================
struct TileNode {
    std::string b3dmName;
    double geometricError = 0.0;
    osg::BoundingSphere boundingSphere;
    osg::BoundingBoxd boundingBox;
    std::vector<TileNode*> children;
};

// ============================================================
//  Texture encoding
// ============================================================
static std::vector<char> EncodeImageAsJpeg(osg::Image* image) {
    std::vector<char> result;
    if (!image || !image->data()) return result;
    std::string tmpJpg = outputDir_tmp + "/_temp_enc.jpg";
    if (osgDB::writeImageFile(*image, tmpJpg)) {
        std::ifstream f(tmpJpg, std::ios::binary | std::ios::ate);
        size_t sz = f.tellg();
        f.seekg(0);
        result.resize(sz);
        f.read(result.data(), sz);
    }
    std::remove(tmpJpg.c_str());
    return result;
}

// ============================================================
//  Geometry collector (with world-space transform)
//  OSGB files have internal MatrixTransform hierarchies.
//  Raw vertex data from osg::Geometry is in object-local space.
//  We must apply the accumulated world matrix to get ENU-local coords
//  that are consistent with ComputeBoundsVisitor's world-space bbox.
// ============================================================
class OsgbGeometryVisitor : public osg::NodeVisitor {
public:
    struct MeshData {
        std::vector<osg::Vec3> vertices;
        std::vector<osg::Vec3> normals;
        std::vector<osg::Vec2> uvs;
        std::vector<unsigned int> indices;
        osg::ref_ptr<osg::Image> image;
    };
    std::vector<MeshData> collectedMeshes;
    osg::Matrix _worldMatrix;

    OsgbGeometryVisitor() : osg::NodeVisitor(osg::NodeVisitor::TRAVERSE_ALL_CHILDREN) {
        _worldMatrix.makeIdentity();
    }

    // Accumulate MatrixTransform
    void apply(osg::MatrixTransform& mt) override {
        osg::Matrix saved = _worldMatrix;
        _worldMatrix.preMult(mt.getMatrix());
        traverse(mt);
        _worldMatrix = saved;
    }

    // Also handle PositionAttitudeTransform (common in OSGB)
    void apply(osg::PositionAttitudeTransform& pat) override {
        osg::Matrix saved = _worldMatrix;
        osg::Matrix localMat;
        localMat.makeIdentity();
        pat.computeLocalToWorldMatrix(localMat, nullptr);
        _worldMatrix.preMult(localMat);
        traverse(pat);
        _worldMatrix = saved;
    }

    void apply(osg::Geode& geode) override {
        for (unsigned int i = 0; i < geode.getNumDrawables(); ++i) {
            osg::Geometry* geom = dynamic_cast<osg::Geometry*>(geode.getDrawable(i));
            if (!geom) continue;

            MeshData mesh;

            // 1. Vertices: object-local -> world-space via accumulated matrix
            osg::Vec3Array* vertArray = dynamic_cast<osg::Vec3Array*>(geom->getVertexArray());
            if (!vertArray) continue;
            for (size_t v = 0; v < vertArray->size(); ++v) {
                osg::Vec3 worldVert = (*vertArray)[v] * _worldMatrix;
                mesh.vertices.push_back(worldVert);
            }

            // 2. Normals: transform by inverse-transpose of world matrix (no translation)
            osg::Vec3Array* normArray = dynamic_cast<osg::Vec3Array*>(geom->getNormalArray());
            if (normArray) {
                // Use the upper-left 3x3 of the world matrix for normals
                osg::Matrix normalMatrix = _worldMatrix;
                normalMatrix.setTrans(0, 0, 0);
                for (size_t n = 0; n < normArray->size(); ++n) {
                    osg::Vec3 wn = osg::Matrix::transform3x3((*normArray)[n], normalMatrix);
                    wn.normalize();
                    mesh.normals.push_back(wn);
                }
            }

            // 3. UVs
            osg::Vec2Array* texArray = dynamic_cast<osg::Vec2Array*>(geom->getTexCoordArray(0));
            if (texArray) {
                for (size_t u = 0; u < texArray->size(); ++u)
                    mesh.uvs.push_back((*texArray)[u]);
            }

            // 4. Indices
            for (unsigned int p = 0; p < geom->getNumPrimitiveSets(); ++p) {
                osg::PrimitiveSet* ps = geom->getPrimitiveSet(p);
                if (ps->getType() == osg::PrimitiveSet::DrawElementsUBytePrimitiveType) {
                    auto* de = static_cast<osg::DrawElementsUByte*>(ps);
                    for (size_t idx = 0; idx < de->size(); ++idx) mesh.indices.push_back(de->getElement(idx));
                } else if (ps->getType() == osg::PrimitiveSet::DrawElementsUShortPrimitiveType) {
                    auto* de = static_cast<osg::DrawElementsUShort*>(ps);
                    for (size_t idx = 0; idx < de->size(); ++idx) mesh.indices.push_back(de->getElement(idx));
                } else if (ps->getType() == osg::PrimitiveSet::DrawElementsUIntPrimitiveType) {
                    auto* de = static_cast<osg::DrawElementsUInt*>(ps);
                    for (size_t idx = 0; idx < de->size(); ++idx) mesh.indices.push_back(de->getElement(idx));
                }
            }

            // 5. Texture
            osg::StateSet* ss = geom->getStateSet();
            if (ss) {
                osg::Texture2D* tex = dynamic_cast<osg::Texture2D*>(ss->getTextureAttribute(0, osg::StateAttribute::TEXTURE));
                if (tex) mesh.image = tex->getImage();
            }
            if (!mesh.vertices.empty())
                collectedMeshes.push_back(mesh);
        }
        traverse(geode);
    }
};

// ============================================================
//  Build B3DM (glTF Y-up)
// ============================================================
static void ExtractOsgbData(osg::Node* node, const std::string& outputB3dmPath) {
    if (!node) return;

    osgUtil::SmoothingVisitor sv;
    node->accept(sv);

    OsgbGeometryVisitor visitor;
    node->accept(visitor);
    if (visitor.collectedMeshes.empty()) return;

    // Shared texture
    osg::ref_ptr<osg::Image> sharedImage;
    for (const auto& m : visitor.collectedMeshes) {
        if (m.image.valid() && m.image->data()) { sharedImage = m.image; break; }
    }
    std::vector<char> jpegBuffer = EncodeImageAsJpeg(sharedImage.get());

    // Build glTF
    std::vector<json> bufferViews, accessors, primitives;
    std::vector<char> binData;

    for (size_t meshIdx = 0; meshIdx < visitor.collectedMeshes.size(); ++meshIdx) {
        const auto& mesh = visitor.collectedMeshes[meshIdx];
        size_t idxSize  = mesh.indices.size()  * sizeof(unsigned int);
        size_t posSize  = mesh.vertices.size() * sizeof(osg::Vec3);
        size_t normSize = mesh.normals.size()  * sizeof(osg::Vec3);
        size_t uvSize   = mesh.uvs.size()      * sizeof(osg::Vec2);

        size_t primStart = binData.size();
        binData.resize(primStart + idxSize + posSize + normSize + uvSize);
        size_t cur = primStart;

        memcpy(binData.data() + cur, mesh.indices.data(), idxSize);
        size_t idxOff = cur; cur += idxSize;
        memcpy(binData.data() + cur, mesh.vertices.data(), posSize);
        size_t posOff = cur; cur += posSize;
        size_t normOff = cur;
        if (normSize > 0) { memcpy(binData.data() + cur, mesh.normals.data(), normSize); cur += normSize; }
        size_t uvOff = cur;
        if (uvSize > 0)   { memcpy(binData.data() + cur, mesh.uvs.data(), uvSize); cur += uvSize; }

        int bvBase = (int)bufferViews.size();
        bool hasNorm = (mesh.normals.size() == mesh.vertices.size());

        // Indices
        bufferViews.push_back({{"buffer",0},{"byteOffset",idxOff},{"byteLength",idxSize},{"target",34963}});
        accessors.push_back({{"bufferView",bvBase},{"componentType",5125},{"count",mesh.indices.size()},{"type","SCALAR"}});

        // Positions
        bufferViews.push_back({{"buffer",0},{"byteOffset",posOff},{"byteLength",posSize},{"target",34962}});
        {
            json acc = {{"bufferView",bvBase+1},{"componentType",5126},{"count",mesh.vertices.size()},{"type","VEC3"}};
            float minX=1e38f,minY=1e38f,minZ=1e38f,maxX=-1e38f,maxY=-1e38f,maxZ=-1e38f;
            for (const auto& v : mesh.vertices) {
                if (v.x()<minX) minX=v.x(); if (v.x()>maxX) maxX=v.x();
                if (v.y()<minY) minY=v.y(); if (v.y()>maxY) maxY=v.y();
                if (v.z()<minZ) minZ=v.z(); if (v.z()>maxZ) maxZ=v.z();
            }
            acc["min"] = {minX,minY,minZ}; acc["max"] = {maxX,maxY,maxZ};
            accessors.push_back(acc);
        }

        // Normals (optional)
        int normAcc = -1;
        if (hasNorm) {
            bufferViews.push_back({{"buffer",0},{"byteOffset",normOff},{"byteLength",normSize},{"target",34962}});
            accessors.push_back({{"bufferView",bvBase+2},{"componentType",5126},{"count",mesh.normals.size()},{"type","VEC3"}});
            normAcc = bvBase + 2;
        }

        // Texcoords (optional)
        int texAcc = -1;
        if (uvSize > 0) {
            int bvDelta = hasNorm ? 3 : 2;
            bufferViews.push_back({{"buffer",0},{"byteOffset",uvOff},{"byteLength",uvSize},{"target",34962}});
            accessors.push_back({{"bufferView",bvBase+bvDelta},{"componentType",5126},{"count",mesh.uvs.size()},{"type","VEC2"}});
            texAcc = bvBase + bvDelta;
        }

        json attrs;
        attrs["POSITION"] = bvBase + 1;
        if (normAcc >= 0) attrs["NORMAL"] = normAcc;
        if (texAcc >= 0)  attrs["TEXCOORD_0"] = texAcc;

        primitives.push_back({
            {"attributes", attrs},
            {"indices", bvBase},
            {"material", 0},
            {"mode", 4}
        });
    }

    // Image bufferView
    size_t imgBvIdx = bufferViews.size();
    bufferViews.push_back({{"buffer",0},{"byteOffset",binData.size()},{"byteLength",jpegBuffer.size()}});
    binData.insert(binData.end(), jpegBuffer.begin(), jpegBuffer.end());

    // glTF JSON
    json gltf;
    gltf["asset"] = {{"version","2.0"}};
    gltf["scene"] = 0;
    gltf["scenes"] = {{{"nodes",{0}}}};
    gltf["nodes"] = {{{"mesh",0}}};
    gltf["materials"] = {{
        {"pbrMetallicRoughness",{
            {"baseColorFactor",{1.0,1.0,1.0,1.0}},
            {"baseColorTexture",{{"index",0}}},
            {"metallicFactor",0.0},
            {"roughnessFactor",1.0}
        }},
        {"extensions",{{"KHR_materials_unlit",json::object()}}},
        {"name","default"}
    }};
    gltf["extensionsUsed"] = {"KHR_materials_unlit"};
    gltf["extensionsRequired"] = {"KHR_materials_unlit"};
    gltf["samplers"] = {{{"magFilter",9729},{"minFilter",9986},{"wrapS",10497},{"wrapT",10497}}};
    gltf["textures"] = {{{"source",0},{"sampler",0}}};
    gltf["images"] = {{{"bufferView",imgBvIdx},{"mimeType","image/jpeg"}}};
    gltf["meshes"] = {{{"primitives",primitives}}};
    gltf["bufferViews"] = bufferViews;
    gltf["accessors"] = accessors;
    gltf["buffers"] = {{{"byteLength",binData.size()}}};

    std::string gltfStr = gltf.dump();
    while (gltfStr.size() % 4 != 0) gltfStr += " ";
    size_t glbLen = 12 + 8 + gltfStr.size() + 8 + binData.size();

    // B3DM header
    std::string ftJson = "{\"BATCH_LENGTH\":1}";
    while (ftJson.size() % 4 != 0) ftJson += " ";
    std::string btJson = "{}";
    while (btJson.size() % 4 != 0) btJson += " ";

    size_t totalLen = 28 + ftJson.size() + btJson.size() + glbLen;

    std::ofstream out(outputB3dmPath, std::ios::binary);
    if (!out.is_open()) return;
    out.write("b3dm", 4);
    unsigned int ver=1;        out.write((char*)&ver,4);
    unsigned int bl=(unsigned)totalLen; out.write((char*)&bl,4);
    unsigned int ftjl=(unsigned)ftJson.size(); out.write((char*)&ftjl,4);
    unsigned int ftbl=0;       out.write((char*)&ftbl,4);
    unsigned int btjl=(unsigned)btJson.size(); out.write((char*)&btjl,4);
    unsigned int btbl=0;       out.write((char*)&btbl,4);
    out.write(ftJson.data(), ftJson.size());
    out.write(btJson.data(), btJson.size());

    // GLB
    out.write("glTF",4);
    unsigned int gv=2;         out.write((char*)&gv,4);
    unsigned int tgl=(unsigned)glbLen; out.write((char*)&tgl,4);
    unsigned int c0l=(unsigned)gltfStr.size(); out.write((char*)&c0l,4);
    out.write("JSON",4);
    out.write(gltfStr.data(), gltfStr.size());
    unsigned int c1l=(unsigned)binData.size(); out.write((char*)&c1l,4);
    out.write("BIN\0",4);
    out.write(binData.data(), binData.size());
}

// ============================================================
//  LOD traversal
// ============================================================
static double CalculateGeometricError(int level, double radius, bool isLeaf) {
    if (isLeaf) return 0.0;
    return (radius * 16.0) / std::pow(2.0, level - 1);
}

static void FindNestedPagedLODs(osg::Group* group, const std::string& currentFileDir,
                                TileNode* node, int level,
                                const std::string& outputDir, const std::string& tileGroup);

static void TraverseOsgbLOD(const std::string& filePath, TileNode* node, int level,
                            const std::string& outputDir, const std::string& tileGroup) {
    std::string fileDir = osgDB::getFilePath(filePath);
    if (!fileDir.empty())
        osgDB::Registry::instance()->getDataFilePathList().push_front(fileDir);

    osg::ref_ptr<osg::Node> rootNode = osgDB::readNodeFile(filePath);
    if (!rootNode.valid()) {
        if (!fileDir.empty()) osgDB::Registry::instance()->getDataFilePathList().pop_front();
        return;
    }

    node->boundingSphere = rootNode->getBound();
    osg::ComputeBoundsVisitor cbv;
    rootNode->accept(cbv);
    node->boundingBox = cbv.getBoundingBox();

    std::string baseName = osgDB::getNameLessExtension(osgDB::getSimpleFileName(filePath));
    node->b3dmName = "./Data/" + tileGroup + "/" + baseName + ".b3dm";

    // Write B3DM
    std::string tileDir = outputDir + "/Data/" + tileGroup;
    fs::create_directories(tileDir);
    ExtractOsgbData(rootNode.get(), tileDir + "/" + baseName + ".b3dm");
    g_processedFileCount++;

    std::vector<std::string> childPaths;
    osg::PagedLOD* plod = dynamic_cast<osg::PagedLOD*>(rootNode.get());

    if (plod) {
        for (size_t i = 0; i < plod->getNumFileNames(); ++i) {
            std::string fn = plod->getFileName(i);
            if (!fn.empty() && fn.find(".osgb") != std::string::npos)
                childPaths.push_back(fileDir + "/" + fn);
        }
    }
    if (rootNode->asGroup() && !plod)
        FindNestedPagedLODs(rootNode->asGroup(), fileDir, node, level, outputDir, tileGroup);

    // Filesystem scan fallback
    if (!plod && node->children.empty()) {
        std::string stem = osgDB::getNameLessExtension(osgDB::getSimpleFileName(filePath));
        auto lp = stem.rfind("_L");
        if (lp != std::string::npos) {
            std::string prefix = stem.substr(0, lp);
            std::string lodStr = stem.substr(lp + 2);
            auto up = lodStr.find('_');
            if (up != std::string::npos) {
                int curLod = std::stoi(lodStr.substr(0, up));
                std::string nextPrefix = prefix + "_L" + std::to_string(curLod + 1) + "_";
                try {
                    for (auto& de : fs::directory_iterator(fileDir)) {
                        std::string n = de.path().filename().string();
                        if (n.find(nextPrefix) == 0 && n.find(".osgb") != std::string::npos)
                            childPaths.push_back(fileDir + "/" + n);
                    }
                    std::sort(childPaths.begin(), childPaths.end());
                } catch (...) {}
            }
        }
    }

    bool isLeaf = (childPaths.empty() && node->children.empty());
    node->geometricError = CalculateGeometricError(level, node->boundingSphere.radius(), isLeaf);

    for (const auto& cp : childPaths) {
        TileNode* child = new TileNode();
        node->children.push_back(child);
        TraverseOsgbLOD(cp, child, level + 1, outputDir, tileGroup);
    }

    if (!fileDir.empty())
        osgDB::Registry::instance()->getDataFilePathList().pop_front();
}

static void FindNestedPagedLODs(osg::Group* group, const std::string& fileDir,
                                TileNode* node, int level,
                                const std::string& outputDir, const std::string& tileGroup) {
    for (size_t i = 0; i < group->getNumChildren(); ++i) {
        osg::Node* child = group->getChild(i);
        osg::PagedLOD* cp = dynamic_cast<osg::PagedLOD*>(child);
        if (cp) {
            for (size_t j = 0; j < cp->getNumFileNames(); ++j) {
                std::string fn = cp->getFileName(j);
                if (!fn.empty() && fn.find(".osgb") != std::string::npos) {
                    TileNode* nc = new TileNode();
                    node->children.push_back(nc);
                    TraverseOsgbLOD(fileDir + "/" + fn, nc, level + 1, outputDir, tileGroup);
                }
            }
        }
        osg::Group* cg = child->asGroup();
        if (cg) FindNestedPagedLODs(cg, fileDir, node, level, outputDir, tileGroup);
    }
}

// ============================================================
//  JSON serialization
// ============================================================
static json BuildBoxArray(const osg::BoundingBoxd& bbox) {
    osg::Vec3d c = bbox.center();
    osg::Vec3d h = (bbox._max - bbox._min) * 0.5;
    // Bbox is in ENU local coords (Z-up), consistent with gltfUpAxis="Z"
    return {c.x(), c.y(), c.z(),
            h.x(), 0.0, 0.0,
            0.0, h.y(), 0.0,
            0.0, 0.0, h.z()};
}

static json SerializeTile(TileNode* node) {
    json j;
    if (node->boundingBox.valid()) {
        j["boundingVolume"] = {{"box", BuildBoxArray(node->boundingBox)}};
    } else {
        osg::Vec3 c = node->boundingSphere.center();
        double r = node->boundingSphere.radius();
        j["boundingVolume"] = {{"box", {c.x(),c.y(),c.z(), r,0,0, 0,r,0, 0,0,r}}};
    }
    j["geometricError"] = node->geometricError;
    // Only add content when b3dmName is non-empty (skip if geometry extraction failed)
    if (!node->b3dmName.empty()) {
        j["content"] = {{"uri", node->b3dmName}};
    }

    if (node->children.empty()) {
        j["children"] = json::array();
    } else {
        j["refine"] = "REPLACE";
        j["children"] = json::array();
        for (auto* c : node->children) {
            // Skip empty children (nodes that failed to load)
            if (c->b3dmName.empty() && c->children.empty()) continue;
            j["children"].push_back(SerializeTile(c));
        }
    }
    return j;
}

// ============================================================
//  main
// ============================================================
int main() {
    // 1. OSG runtime environment
    const char* oldPath = getenv("PATH");
    std::string newPath = "D:/vcpkg/installed/x64-windows/debug/bin;"
                        + std::string(oldPath ? oldPath : "");
    _putenv(("PATH=" + newPath).c_str());
    _putenv("OSG_LIBRARY_PATH=D:/vcpkg/installed/x64-windows/debug/plugins/osgPlugins-3.6.5");
    osgDB::Registry::instance()->getLibraryFilePathList().push_front(
        "D:/vcpkg/installed/x64-windows/debug/plugins/osgPlugins-3.6.5");

    // GDAL/PROJ data paths (required for coordinate transform)
    _putenv("GDAL_DATA=D:/vcpkg/installed/x64-windows/share/gdal");
    _putenv("PROJ_DATA=D:/vcpkg/installed/x64-windows/share/proj");
    GDALAllRegister();

    // 2. Paths
    std::string root_dir   = "E:/learning/data/1";
    std::string data_dir   = root_dir + "/Data";
    std::string output_dir = "E:/learning/data/output/OSG_CJIAJIA";
    outputDir_tmp = output_dir;

    // 3. Parse metadata.xml -> compute WGS84 origin
    std::string metaPath = root_dir + "/metadata.xml";
    if (!parse_metadata_and_init_origin(metaPath)) {
        std::cerr << "[FATAL] Failed to parse metadata.xml, coordinate transform unavailable" << std::endl;
        std::system("pause");
        return -1;
    }

    // 4. Build ENU->ECEF transform matrix
    auto enuToEcef = build_enu_to_ecef_matrix();

    std::cout << "=======================================================" << std::endl;
    std::cout << "===  OSGB -> 3D Tiles (projected->WGS84->ENU)       ===" << std::endl;
    std::cout << "===  Origin: lon=" << g_OriginLon << " lat=" << g_OriginLat
              << " h=" << g_OriginHeight << "                       ===" << std::endl;
    std::cout << "=======================================================" << std::endl;

    // 5. Scan tiles
    fs::create_directories(output_dir);
    if (!fs::exists(data_dir)) {
        std::cerr << "[ERROR] Data directory not found: " << data_dir << std::endl;
        std::system("pause");
        return -1;
    }

    std::vector<TileNode*> topTiles;
    for (const auto& entry : fs::directory_iterator(data_dir)) {
        if (!entry.is_directory()) continue;
        std::string tileName = entry.path().filename().string();
        fs::path startOsgb = entry.path() / (tileName + ".osgb");
        if (!fs::exists(startOsgb)) continue;

        std::cout << "\n>>> Processing tile: " << tileName << std::endl;
        g_processedFileCount = 0;
        TileNode* tileRoot = new TileNode();
        TraverseOsgbLOD(startOsgb.string(), tileRoot, 1, output_dir, tileName);
        std::cout << "  -> " << g_processedFileCount << " OSGB files processed" << std::endl;
        topTiles.push_back(tileRoot);
    }

    if (topTiles.empty()) {
        std::cerr << "[ERROR] No valid tiles found" << std::endl;
        std::system("pause");
        return -1;
    }

    // 6. Build tileset.json
    json tileset;
    tileset["asset"] = {{"version","1.0"}, {"gltfUpAxis","Z"}};

    json root;
    root["transform"] = enuToEcef;
    root["refine"] = "REPLACE";
    root["children"] = json::array();

    double globalMaxGE = 0.0;
    for (auto* t : topTiles) {
        root["children"].push_back(SerializeTile(t));
        if (t->geometricError > globalMaxGE) globalMaxGE = t->geometricError;
    }

    root["geometricError"] = globalMaxGE * 2.0;
    if (!topTiles.empty() && topTiles[0]->boundingBox.valid()) {
        root["boundingVolume"] = {{"box", BuildBoxArray(topTiles[0]->boundingBox)}};
    }
    tileset["geometricError"] = globalMaxGE * 2.0;
    tileset["root"] = root;

    std::ofstream out(output_dir + "/tileset.json");
    out << tileset.dump(4);
    out.close();

    int b3dmCount = 0;
    for (const auto& e : fs::recursive_directory_iterator(output_dir))
        if (e.path().extension() == ".b3dm") b3dmCount++;

    std::cout << "\n=======================================================" << std::endl;
    std::cout << "  Done! B3DM files: " << b3dmCount << std::endl;
    std::cout << "  tileset.json -> " << output_dir << "/tileset.json" << std::endl;
    std::cout << "  Load this path in Cesium" << std::endl;
    std::cout << "=======================================================" << std::endl;

    for (auto* t : topTiles) delete t;

    std::system("pause");
    return 0;
}
