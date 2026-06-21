/*
    File added for exercise P3
*/

#include <nori/bsdf.h>
#include <nori/integrator.h>
#include <nori/sampler.h>
#include <nori/emitter.h>
#include <nori/scene.h>

NORI_NAMESPACE_BEGIN

struct PathInfo {
public:
    unsigned int depth;
    Color3f pathThroughput;

    //Return a human-readable string summary
    std::string toString() const {
        return tfm::format("[%d, %f, %f, %f]", depth, pathThroughput[0], pathThroughput[1], pathThroughput[2]);
    }
};

class PathTracingNEE : public Integrator {
    enum class SAMPLING_MODE { MATERIAL, LIGHT, MIS };

public:
    PathTracingNEE(const PropertyList& propList) {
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
        Color3f L(0.f);
        float W = 1.f;

        PathInfo pathInfo;
        pathInfo.depth = 0;
        pathInfo.pathThroughput.setOnes();

        L = LiRecursive(scene, sampler, ray, pathInfo);

        return L;
    }

#define MAX_PATH_LENGTH 512
    Color3f LiRecursive(const Scene* scene, Sampler* sampler, const Ray3f& ray, PathInfo& pathInfo) const {
        Color3f L(0.f);

        Intersection its;
        if (!scene->rayIntersect(ray, its))
            return L;

        // EMISION (solo desde camara o tras rebote especular)
        if (its.mesh->isEmitter()) {
            EmitterQueryRecord lRec(ray.o, its.p, its.shFrame.n, -ray.d);
            if(pathInfo.depth == 0)
                L += its.mesh->getEmitter()->eval(lRec);
        }        

        // ILUMINACION DIRECTA CON SAMPLING DE LA LUZ
        Color3f direct(0.f);
        EmitterQueryRecord lRec(its.p, its.shFrame.n);
        Color3f radiance2 = scene->sampleEmitter(lRec, *sampler);

        if (!radiance2.isZero() && lRec.pdfSolidAngle > 0.0f) {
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
                BSDFQueryRecord bRec2(wo_local);
                bRec2.wo = wi_local;
                bRec2.measure = ESolidAngle;
                Color3f brdfWeight2 = its.mesh->getBSDF()->eval(bRec2);

                // coseno de theta en el punto p (n * wi)
                float cosTheta = Frame::cosTheta(wi_local);

                if (!brdfWeight2.isZero() && cosTheta > 0.f) {
                    float pdf_mat = its.mesh->getBSDF()->pdf(bRec2);
                    float pdf_light = lRec.pdfImp * lRec.pdfSolidAngle;

                    float weight_light = pdf_light / (pdf_mat + pdf_light);
                    direct = ((brdfWeight2 * radiance2 * cosTheta) / lRec.pdfSolidAngle) * weight_light;
                }
            }
        }
        L += direct;

        // RULETA RUSA
        pathInfo.depth++;
        float probRR = 1.0f;
        if (pathInfo.depth > 3) {
            probRR = std::max(pathInfo.pathThroughput[0], std::max(pathInfo.pathThroughput[1], pathInfo.pathThroughput[2]));
            probRR = std::max(0.05f, std::min(probRR, 0.95f));
            if (pathInfo.depth > MAX_PATH_LENGTH && sampler->next1D() <= probRR)
                return L;
            pathInfo.pathThroughput /= probRR;
        }

        // ILUMINACIÓN INDIRECTA CON SAMPLING DE BSDF
        BSDFQueryRecord bRec(its.toLocal(-ray.d));
        Color3f brdfWeight = its.mesh->getBSDF()->sample(bRec, sampler->next2D());
        pathInfo.pathThroughput *= brdfWeight;
        Vector3f wo_global = its.toWorld(bRec.wo);
        Ray3f ray2(its.p, wo_global);
        Intersection its2;
        if (scene->rayIntersect(ray2, its2) && its2.mesh->isEmitter()) {
            const Emitter* e = its2.mesh->getEmitter();

            EmitterQueryRecord lRec2;
            lRec2.emitter = e;
            lRec2.p_ref = its.p;
            lRec2.p_sample = its2.p;
            lRec2.n_ref = its2.geoFrame.n;
            lRec2.dist = (its2.p - its.p).norm();
            lRec2.wi = (its.p - its2.p).normalized();
            Color3f radiance = e->eval(lRec2);


            float weight_mat(1.f);
            if (bRec.measure != EDiscrete) {
                float pdf_mat = its.mesh->getBSDF()->pdf(bRec);
                float pdf_light = scene->getPdf(lRec2.emitter) * e->pdfSolidAngle(lRec2);
                if (pdf_mat > 0.f && pdf_light > 0)
                    weight_mat = pdf_mat / (pdf_mat + pdf_light);
            }

            L += brdfWeight * radiance * weight_mat;
            L /= 2;
        }

        L += brdfWeight * LiRecursive(scene, sampler, ray2, pathInfo);

        return  L;
    }

    std::string toString() const {
        return tfm::format(
            "Path[\n"
            "  method = %s,\n"
            "]",
            m_sampling == SAMPLING_MODE::MATERIAL ? "material" :
            (m_sampling == SAMPLING_MODE::LIGHT ? "light" : "MIS")
        );
    }

private:
    SAMPLING_MODE m_sampling;
};

NORI_REGISTER_CLASS(PathTracingNEE, "path_nee");
NORI_NAMESPACE_END