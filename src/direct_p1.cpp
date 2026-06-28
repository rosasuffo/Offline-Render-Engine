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
class DirectIlluminationP1 : public Integrator {
    enum class SAMPLING_MODE {MATERIAL, LIGHT, MIS};

public:
    DirectIlluminationP1(const PropertyList &propList) {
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

        // MIS NO IMPLEMENTADO
        if (m_sampling == SAMPLING_MODE::MIS)
            return res;

        // si el rayo interseca con luz, devolver radiancia
        if (its.mesh->isEmitter()) {
            EmitterQueryRecord lRec(ray.o, its.p, its.shFrame.n, -ray.d);
            res = its.mesh->getEmitter()->eval(lRec);
            return res;
        }

        // si interseca con material de la escena
        BSDFQueryRecord bRec(its.toLocal(-ray.d));
        Color3f brdfWeight = its.mesh->getBSDF()->sample(bRec, sampler->next2D());
        res = brdfWeight;

        Color3f radiance(0.f);
        if (m_sampling == SAMPLING_MODE::LIGHT) {
            // lanzar segundo rayo y, si interseca con luz, evaluar su radiancia para ponderarla por el material
            Ray3f shadowRay(its.p, its.toWorld(bRec.wo));
            Intersection its2;
            if (scene->rayIntersect(shadowRay, its2)) {
                if (its2.mesh->isEmitter()) {
                    EmitterQueryRecord lRec(its.p, its2.p, its2.shFrame.n, -shadowRay.d);
                    radiance = its2.mesh->getEmitter()->eval(lRec);
                }
            }
            res *= radiance;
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

NORI_REGISTER_CLASS(DirectIlluminationP1, "direct_p1");
NORI_NAMESPACE_END
