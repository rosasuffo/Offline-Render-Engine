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

class PathTracing : public Integrator {
	enum class SAMPLING_MODE {MATERIAL, LIGHT, MIS};

public:
    PathTracing(const PropertyList& propList) {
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

#define MAX_PATH_LENGTH 1024
    Color3f LiRecursive(const Scene* scene, Sampler* sampler, const Ray3f& ray, PathInfo& pathInfo) const {
        Color3f L(0.f);

        Intersection its;
        if (!scene->rayIntersect(ray, its))
            return L;

        if (its.mesh->isEmitter()) {
            EmitterQueryRecord lRec(ray.o, its.p, its.shFrame.n, -ray.d);
            L += its.mesh->getEmitter()->eval(lRec);            
        }

        BSDFQueryRecord bRec(its.toLocal(-ray.d));
        Color3f brdfWeight = its.mesh->getBSDF()->sample(bRec, sampler->next2D());
        pathInfo.pathThroughput *= brdfWeight;

        Vector3f wo_global = its.toWorld(bRec.wo);
        Ray3f nextRay(its.p, wo_global);
        pathInfo.depth++;

        if (pathInfo.depth > 3) {
            float probRR = std::max(pathInfo.pathThroughput[0], std::max(pathInfo.pathThroughput[1], pathInfo.pathThroughput[2]));
            probRR = std::max(0.05f, std::min(probRR,0.95f));
            if (pathInfo.depth > MAX_PATH_LENGTH && sampler->next1D() <= probRR)
                return L;
            pathInfo.pathThroughput /= probRR;
        }
                
        L += LiRecursive(scene, sampler, nextRay, pathInfo);

        return L * brdfWeight;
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

NORI_REGISTER_CLASS(PathTracing, "path");
NORI_NAMESPACE_END