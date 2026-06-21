#pragma once

#include <nori/object.h>

NORI_NAMESPACE_BEGIN

/**
 * \brief Convenience data structure used to pass multiple
 * parameters to the evaluation and sampling routines in \ref BSDF
 */
struct EmitterQueryRecord {
    // pto origen
    Point3f p_ref;
    // pto a muestrear
    Point3f p_sample;
    // normal del punto origen
    Normal3f n_ref;
    // normal del punto a muestrear
    Normal3f n_sample;
    // Direccion del punto a muestrear al punto origen
    Vector3f wi;
    // Distancia del punto a muestrear al punto origen
    float dist;
    // Sampled PDF Solid Angle
    float pdfSolidAngle = 0.0f;

    float pdfImp = 0.f;
    // Pointer to the sampled emitter
    const Emitter* emitter;

    EmitterQueryRecord() : emitter(nullptr) { }
    EmitterQueryRecord(const Point3f& p_ref, const Normal3f &n_ref) : p_ref(p_ref), n_ref(n_ref), emitter(nullptr) { }
    EmitterQueryRecord(const Point3f& p_ref, const Point3f& p_sample, const Normal3f& n_ref, const Vector3f& wi)
        : p_ref(p_ref), p_sample(p_sample), n_ref(n_ref), emitter(nullptr), wi(wi) { }

    /// Return a human-readable string summary
    std::string toString() const;
};

/**
 * \brief Superclass of all emitters
 */
class Emitter : public NoriObject {
public:
    /**
     * \brief Direct illumination sampling: given a reference point in the
     * scene, sample an emitter position that contributes towards it
     * or fail.
     *
     * Given an arbitrary reference point in the scene, this method
     * samples a position on the emitter that has a nonzero contribution
     * towards that point. Note that this does not yet account for visibility.
     *
     * Ideally, the implementation should importance sample the product of
     * the emission profile and the geometry term between the reference point
     * and the position on the emitter.
     *
     * \param lRec
     *    A lumaire query record that specifies the reference point.
     *    After the function terminates, it will be populated with the
     *    position sample and related information
     *
     * \param sample
     *    A uniformly distributed 2D vector
     *
     * \return
     *    An importance weight associated with the sample. Includes
     *    any geometric terms between the emitter and the reference point.
     */
    virtual Color3f sample(EmitterQueryRecord& lRec,
        const Point2f& sample) const = 0;

    /**
     * \brief Compute the sampling density of the direct illumination technique
     * implemented by \ref sample() with respect to the solid angle measure
     */
    virtual float pdfSolidAngle(const EmitterQueryRecord& lRec) const = 0;

    /// Evaluate the emitted radiance
    virtual Color3f eval(const EmitterQueryRecord& lRec) const = 0;

    /// Evaluate the emitted luminance
    virtual float getLuminance() const = 0;

    /// Not all emitters have a mesh, but this method is needed to get access in such case
    virtual Mesh* getMesh() const { return nullptr; }
    /**
     * \brief Return the type of object (i.e. Mesh/Emitter/etc.)
     * provided by this instance
     * */
    EClassType getClassType() const { return EEmitter; }
};

inline std::string EmitterQueryRecord::toString() const {
    return tfm::format(
        "EmitterQueryRecord[\n"
        "  emitter = \"%s\",\n"
        "]",
        indent(emitter->toString())
    );
}

NORI_NAMESPACE_END
