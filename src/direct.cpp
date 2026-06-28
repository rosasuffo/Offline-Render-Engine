/*
	File added for exercise P2
*/

#include <nori/bsdf.h>
#include <nori/integrator.h>
#include <nori/sampler.h>
#include <nori/emitter.h>
#include <nori/scene.h>

NORI_NAMESPACE_BEGIN

/**
 * \brief Direct illumination: integrator that implements material sampling, emitter light sampling,
 and some basic multiple importance sampling.
 */
class DirectIllumination : public Integrator {
    enum class SAMPLING_MODE {MATERIAL, LIGHT, MIS};

public:
    DirectIllumination(const PropertyList &propList) {
        /* Sampling mode */
        std::string sampling = propList.getString("sampling", "material");
        if (sampling == std::string("MIS"))
        {
            m_sampling = SAMPLING_MODE::MIS;
        }
        else if (sampling == std::string("light"))
        {
            m_sampling = SAMPLING_MODE::LIGHT;
        }
        else
        {
            m_sampling = SAMPLING_MODE::MATERIAL;
        }
    }

    Color3f Li(const Scene* scene, Sampler* sampler, const Ray3f& ray) const {
        Color3f res(0.f);

        Intersection its;
        if (!scene->rayIntersect(ray, its))
            return res;

        // si el rayo interseca con luz, devolver radiancia
        if (its.mesh->isEmitter()) {
            EmitterQueryRecord lRec(ray.o, its.p, its.shFrame.n, -ray.d);
            res = its.mesh->getEmitter()->eval(lRec);
            return res;
        }

        if (m_sampling == SAMPLING_MODE::LIGHT || m_sampling == SAMPLING_MODE::MIS) {

            // importance sampling de la luz
            EmitterQueryRecord lRec(its.p,its.shFrame.n);
            Color3f radiance = scene->sampleEmitter(lRec, *sampler);

            if (radiance.isZero() || lRec.pdfSolidAngle == 0.0f) return Color3f(0.0f);

            // comprobar visibilidad
            const float eps = 1e-3f;
            float sgn = (lRec.n_ref.dot(lRec.wi) > 0.f) ? 1.f : -1.f;
            Ray3f shadowRay(its.p + its.shFrame.n * (sgn * eps), lRec.wi, eps, lRec.dist * (1.0f - eps));

            Intersection its2;
            bool occ = scene->rayIntersect(shadowRay, its2);

            if (occ) {
                if (its2.mesh->isEmitter() && std::abs(its2.t - lRec.dist) < 1e-2f)
                    occ = false;
            }

            if (!occ) 
            {
                Vector3f wi_local = its.toLocal(lRec.wi);
                Vector3f wo_local = its.toLocal(-ray.d);

                // si es material, obtener propiedades
                BSDFQueryRecord bRec(wo_local);
                bRec.wo = wi_local;
                bRec.measure = ESolidAngle;
                Color3f brdfWeight = its.mesh->getBSDF()->eval(bRec);

                // coseno de theta en el punto p (n * wi)
                float cosTheta = Frame::cosTheta(wi_local);
                    
                if (m_sampling == SAMPLING_MODE::MIS) {
                    float pdf_mat = its.mesh->getBSDF()->pdf(bRec);
                    float pdf_light = lRec.pdfImp * lRec.pdfSolidAngle;

                    float weight_light = pdf_light / (pdf_mat + pdf_light);
                    res += ((brdfWeight * radiance * cosTheta) / lRec.pdfSolidAngle) * weight_light;
                }
                else {
                    res += (brdfWeight * radiance * cosTheta) / lRec.pdfSolidAngle;

                }
            }    
        }
        
        if (m_sampling == SAMPLING_MODE::MATERIAL || m_sampling == SAMPLING_MODE::MIS) {
            BSDFQueryRecord bRec(its.toLocal(-ray.d));
            Color3f brdfWeight = its.mesh->getBSDF()->sample(bRec, sampler->next2D());

            Vector3f wo_global = its.toWorld(bRec.wo);
            Ray3f ray2(its.p, wo_global);

            Intersection its2;
            if (scene->rayIntersect(ray2, its2) && its2.mesh->isEmitter()) {
                const Emitter* e = its2.mesh->getEmitter();

                EmitterQueryRecord lRec2;
                lRec2.emitter = e;
                lRec2.p_ref = its.p;
                lRec2.p_sample = its2.p;
                lRec2.n_ref = its.shFrame.n;
				lRec2.n_sample = its2.shFrame.n;
                lRec2.dist = (its2.p - its.p).norm();
                lRec2.wi = (its.p - its2.p).normalized();
                Color3f radiance = e->eval(lRec2);

                if (m_sampling == SAMPLING_MODE::MIS) {
                    float pdf_mat = its.mesh->getBSDF()->pdf(bRec);
                    float pdf_light = scene->getPdf(lRec2.emitter) * e->pdfSolidAngle(lRec2);

                    float weight_mat(0.f);
                    if (pdf_mat > 0.f) {
                        weight_mat = pdf_mat / (pdf_mat + pdf_light);
                    }

                    res += (brdfWeight * radiance) * weight_mat;
                }
                else {
                    res += radiance * brdfWeight;
                }
            }

        }
        return res;
    }

    std::string toString() const {
        return tfm::format(
            "DirectIllumination[\n"
            "  method = %s,\n"
            "]",
            m_sampling == SAMPLING_MODE::MATERIAL ? "material" :
                (m_sampling == SAMPLING_MODE::LIGHT ? "light" : "MIS")
        );
    }
private:
    SAMPLING_MODE m_sampling;
};

NORI_REGISTER_CLASS(DirectIllumination, "direct");
NORI_NAMESPACE_END
