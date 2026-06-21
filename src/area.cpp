#include <nori/emitter.h>
#include <nori/mesh.h>

NORI_NAMESPACE_BEGIN

/**
 * \brief Simple area emitter with uniform emittance
 */
class AreaEmitter : public Emitter {
public:
    AreaEmitter(const PropertyList &propList) : m_mesh(NULL) {
        /* Emitted radiance */
        m_radiance = propList.getColor("radiance");
    }

    Color3f sample(EmitterQueryRecord &lRec, const Point2f &sample) const {
        Normal3f pNormal;
        Point3f p = m_mesh->samplePoint(sample, pNormal);  // obtener punto aleatorio de la malla dell emisor
        lRec.n_sample = pNormal; 
        lRec.p_sample = p;        
        lRec.dist = (p - lRec.p_ref).norm();
        lRec.wi = (p - lRec.p_ref).normalized();  
        lRec.pdfSolidAngle = pdfSolidAngle(lRec);

        return m_radiance;
    }

    float pdfSolidAngle(const EmitterQueryRecord &lRec) const {
        // pw = pA * (d^2 / cos(theta_l))
        // d : direccion del rayo (del pto de la luz al pto de la escena) = wi
        // theta_l : angulo entre la normal de la luz y d
        // pA : probabilidad basada en area total de la malla = 1 / area total de la malla
        float area = m_mesh->totalSurfaceArea();
        float costheta = lRec.n_sample.dot(-lRec.wi);
        if (costheta <= 0.0f) return 0.0f;
        return (lRec.p_sample - lRec.p_ref).squaredNorm() / (costheta * area);
    }

    Color3f eval(const EmitterQueryRecord &lRec) const {
        // COMPLETAR
        // luces de area de radiancia uniforme.
        // comprobar si la direccion del rayo incidente está alineado con la normal
        if ((lRec.n_ref).dot(lRec.wi) <= 0.0f)
            return Color3f(0.f);
        return m_radiance;
    }

    float getLuminance() const override {
        return m_radiance[0] * 0.2126f + m_radiance[1] * 0.7152f + m_radiance[2] * 0.0722f;
    }

    Mesh* getMesh() const override {
        return m_mesh;
    }

    void setParent(NoriObject *object) {
        if (object->getClassType() != EMesh)
            throw NoriException("AreaEmitter: attached to a non-mesh object!");
        m_mesh = static_cast<Mesh *>(object);
    }

    std::string toString() const {
        return tfm::format("AreaEmitter[radiance=%s]", m_radiance.toString());
    }
private:
    Color3f m_radiance;
    Mesh *m_mesh;
    DiscretePDF m_pdf;
};

NORI_REGISTER_CLASS(AreaEmitter, "area");
NORI_NAMESPACE_END
