/*
    This file is part of Nori, a simple educational ray tracer

    Copyright (c) 2015 by Wenzel Jakob

    Nori is free software; you can redistribute it and/or modify
    it under the terms of the GNU General Public License Version 3
    as published by the Free Software Foundation.

    Nori is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this program. If not, see <http://www.gnu.org/licenses/>.
*/

#include <nori/mesh.h>
#include <nori/bbox.h>
#include <nori/bsdf.h>
#include <nori/emitter.h>
#include <nori/warp.h>
#include <Eigen/Geometry>

NORI_NAMESPACE_BEGIN

static inline void canonicalToBarycntric(const Point2f& p, float& a, float& b, float& c) {
    const float x = p[0];
    const float y = p[1];
    c = y;
    const float s = 1.f - c;
    b = 0.5f * (x + s);
    a = s - b;
}

Mesh::Mesh() { }

Mesh::~Mesh() {
    delete m_bsdf;
    delete m_emitter;
}

void Mesh::activate() {
    if (!m_bsdf) {
        /* If no material was assigned, instantiate a diffuse BRDF */
        m_bsdf = static_cast<BSDF *>(
            NoriObjectFactory::createInstance("diffuse", PropertyList()));
    }

    // inicializacion discrete pdf con areas de los triángulos de la malla
    dpdf = new DiscretePDF();
    dpdf->reserve(getTriangleCount());
    for (int i = 0; i < getTriangleCount(); i++) dpdf->append(surfaceArea(i));
    dpdf->normalize();
}

float Mesh::surfaceArea(uint32_t index) const {
    uint32_t i0 = m_F(0, index), i1 = m_F(1, index), i2 = m_F(2, index);

    const Point3f p0 = m_V.col(i0), p1 = m_V.col(i1), p2 = m_V.col(i2);

    return 0.5f * Vector3f((p1 - p0).cross(p2 - p0)).norm();
}
float Mesh::totalSurfaceArea() const {
    float area = 0;
    for (uint32_t i = 0; i < getTriangleCount(); i++) {
        area += surfaceArea(i);
    }
    return area;
}

bool Mesh::rayIntersect(uint32_t index, const Ray3f &ray, float &u, float &v, float &t) const {
    uint32_t i0 = m_F(0, index), i1 = m_F(1, index), i2 = m_F(2, index);
    const Point3f p0 = m_V.col(i0), p1 = m_V.col(i1), p2 = m_V.col(i2);

    /* Find vectors for two edges sharing v[0] */
    Vector3f edge1 = p1 - p0, edge2 = p2 - p0;

    /* Begin calculating determinant - also used to calculate U parameter */
    Vector3f pvec = ray.d.cross(edge2);

    /* If determinant is near zero, ray lies in plane of triangle */
    float det = edge1.dot(pvec);

    if (det > -1e-8f && det < 1e-8f)
        return false;
    float inv_det = 1.0f / det;

    /* Calculate distance from v[0] to ray origin */
    Vector3f tvec = ray.o - p0;

    /* Calculate U parameter and test bounds */
    u = tvec.dot(pvec) * inv_det;
    if (u < 0.0 || u > 1.0)
        return false;

    /* Prepare to test V parameter */
    Vector3f qvec = tvec.cross(edge1);

    /* Calculate V parameter and test bounds */
    v = ray.d.dot(qvec) * inv_det;
    if (v < 0.0 || u + v > 1.0)
        return false;

    /* Ray intersects triangle -> compute t */
    t = edge2.dot(qvec) * inv_det;

    return t >= ray.mint && t <= ray.maxt;
}

BoundingBox3f Mesh::getBoundingBox(uint32_t index) const {
    BoundingBox3f result(m_V.col(m_F(0, index)));
    result.expandBy(m_V.col(m_F(1, index)));
    result.expandBy(m_V.col(m_F(2, index)));
    return result;
}

Point3f Mesh::getCentroid(uint32_t index) const {
    return (1.0f / 3.0f) *
        (m_V.col(m_F(0, index)) +
         m_V.col(m_F(1, index)) +
         m_V.col(m_F(2, index)));
}

Normal3f Mesh::getNormal(uint32_t index) const {
    return (1.0f / 3.0f) *
        (m_N.col(m_F(0, index)) +
         m_N.col(m_F(1, index)) +
         m_N.col(m_F(2, index)));
}

void Mesh::addChild(NoriObject *obj) {
    switch (obj->getClassType()) {
        case EBSDF:
            if (m_bsdf)
                throw NoriException(
                    "Mesh: tried to register multiple BSDF instances!");
            m_bsdf = static_cast<BSDF *>(obj);
            break;

        case EEmitter: {
                Emitter *emitter = static_cast<Emitter *>(obj);
                if (m_emitter)
                    throw NoriException(
                        "Mesh: tried to register multiple Emitter instances!");
                m_emitter = emitter;
            }
            break;

        default:
            throw NoriException("Mesh::addChild(<%s>) is not supported!",
                                classTypeName(obj->getClassType()));
    }
}

Point3f Mesh::samplePoint(const Point2f &sample, Normal3f &pNormal) const{
    // 1. seleccionar triángulo de la malla, con probabilidad proporcional al area
    // se usa método de inversión para funciones de probabilidad discreta.
    float sampleX = sample[0];
    uint32_t tr_idx = dpdf->sampleReuse(sampleX);

    // 2. seleccionar sample aleatorio de un triangulo con warp
    // el punto 2d que devuelve es la posicion dentro del triangulo
    // esta en coord baricentricas. Son la u y la v.
    Point2f new_sample = Point2f(sampleX, sample[1]);
    Point2f p = Warp::squareToTent(new_sample);

    // 3. con el triangulo de la malla  y el punto aleatorio del triangulo,
    // se obtiene la coordenada 3d de la malla 
    float a, b, c;
    // opcion 1
    //canonicalToBarycntric(p, a, b, c);
    // opcion 2
    a = p[0];
    b = p[1];
    c = 1.0 - p[0] - p[1];

    uint32_t idx_A = m_F(0, tr_idx);
    uint32_t idx_B = m_F(1, tr_idx);
    uint32_t idx_C = m_F(2, tr_idx);
    Point3f A = m_V.col(idx_A);
    Point3f B = m_V.col(idx_B);
    Point3f C = m_V.col(idx_C);

    Point3f p3D = a * A + b * B + c * C;

    // Devolver la normal del triangulo
    Vector3f edge1 = B - A;
    Vector3f edge2 = C - A;
    pNormal = edge1.cross(edge2).normalized();

    return p3D;
}

std::string Mesh::toString() const {
    return tfm::format(
        "Mesh[\n"
        "  name = \"%s\",\n"
        "  vertexCount = %i,\n"
        "  triangleCount = %i,\n"
        "  bsdf = %s,\n"
        "  emitter = %s\n"
        "]",
        m_name,
        m_V.cols(),
        m_F.cols(),
        m_bsdf ? indent(m_bsdf->toString()) : std::string("null"),
        m_emitter ? indent(m_emitter->toString()) : std::string("null")
    );
}

std::string Intersection::toString() const {
    if (!mesh)
        return "Intersection[invalid]";

    return tfm::format(
        "Intersection[\n"
        "  p = %s,\n"
        "  t = %f,\n"
        "  uv = %s,\n"
        "  shFrame = %s,\n"
        "  geoFrame = %s,\n"
        "  mesh = %s\n"
        "]",
        p.toString(),
        t,
        uv.toString(),
        indent(shFrame.toString()),
        indent(geoFrame.toString()),
        mesh ? mesh->toString() : std::string("null")
    );
}

NORI_NAMESPACE_END
