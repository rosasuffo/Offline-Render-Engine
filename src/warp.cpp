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

#include <nori/warp.h>
#include <nori/vector.h>
#include <nori/frame.h>

NORI_NAMESPACE_BEGIN

#define M_PI_OVER_2 1.57079632679489661923f
#define M_PI_OVER_4 0.785398163397448309616f

Point2f Warp::squareToUniformSquare(const Point2f &sample) {
    return sample;
}

float Warp::squareToUniformSquarePdf(const Point2f &sample) {
    return ((sample.array() >= 0).all() && (sample.array() <= 1).all()) ? 1.0f : 0.0f;
}

Point2f Warp::squareToTent(const Point2f &sample) {
    //throw NoriException("Warp::squareToTent() is not yet implemented!");
    Point2f A = Point2f(-1.0f, 0.0f);
    Point2f B = Point2f(1.0f, 0.0f);
    Point2f C = Point2f(0.0f, 1.0f);

	float s = sqrt(sample[0]);

    float alpha = 1 - s;
    float betha = sample[1] * s;
    float gamma = 1 - alpha - betha;

    return A * alpha + B * betha + C * gamma;
}

float Warp::squareToTentPdf(const Point2f &p) {
    //throw NoriException("Warp::squareToTentPdf() is not yet implemented!");
    
    // p has to be inside the triangle with vertex A(-1,0), B(1,0), C(0,1)
	// 1/area of the triangle ABC
    if (p[1] >= 0.0 && p[1] <= 1.0) 
    {
        float maxX = 1 - p[1];
        if (p[0] >= -maxX && p[0] <= maxX) return 1;
	}

    return 0;
}

Point2f Warp::squareToUniformDisk(const Point2f &sample) {
    throw NoriException("Warp::squareToUniformDisk() is not yet implemented!");
}

float Warp::squareToUniformDiskPdf(const Point2f &p) {
    throw NoriException("Warp::squareToUniformDiskPdf() is not yet implemented!");
}

Vector3f Warp::squareToUniformSphere(const Point2f &sample) {
    throw NoriException("Warp::squareToUniformSphere() is not yet implemented!");

}

float Warp::squareToUniformSpherePdf(const Vector3f &v) {
    throw NoriException("Warp::squareToUniformSpherePdf() is not yet implemented!");
}

Vector3f Warp::squareToUniformHemisphere(const Point2f &sample) {
    //throw NoriException("Warp::squareToUniformHemisphere() is not yet implemented!");
    
    // coordenadas polares
    float theta = acos(sample[0]);
    float phi = 2 * M_PI * sample[1];

    float x = sin(theta) * cos(phi);
    float y = sin(theta) * sin(phi);
    float z = sample[0]; // cos(theta)

    return Vector3f(x, y, z);
}

float Warp::squareToUniformHemispherePdf(const Vector3f &v) {
    //throw NoriException("Warp::squareToUniformHemispherePdf() is not yet implemented!");
    float p = 1 / (M_PI * 2);
    if(v[2] >= 0) return p;
}

Vector3f Warp::squareToCosineHemisphere(const Point2f &sample) {
    //throw NoriException("Warp::squareToCosineHemisphere() is not yet implemented!");

    // mapear sample a [-1,1]^2
    Point2f sample2 = 2 * sample - Vector2f(1, 1);

	if (sample2[0] == 0 && sample2[1] == 0) 
        return Vector3f(0, 0, 1); 

    // mapeo cocentrico
    float theta, r;
    if (abs(sample2[0]) > abs(sample2[1])) {
        r = sample2[0];
        theta = M_PI_OVER_4 * (sample2[1] / sample2[0]);
    }
    else {
        r = sample2[1]; 
        theta = M_PI_OVER_2 - M_PI_OVER_4 * (sample2[0] / sample2[1]);
    }
    Point2f cocentricPt = r * Point2f(cos(theta), sin(theta));

    // calculo de Z
    float z = sqrt(std::max(0.f, 1 - cocentricPt[0] * cocentricPt[0] - cocentricPt[1] * cocentricPt[1]));

    return Vector3f(cocentricPt[0], cocentricPt[1], z);
}

float Warp::squareToCosineHemispherePdf(const Vector3f &v) {
    //throw NoriException("Warp::squareToCosineHemispherePdf() is not yet implemented!");
    // p = cos(theta) * (1/PI)
    float p = v[2] * (1 / M_PI);
    if (v[2] > 0) return p;
    else return 0;
}

Vector3f Warp::squareToBeckmann(const Point2f &sample, float alpha) {
    throw NoriException("Warp::squareToBeckmann() is not yet implemented!");
}

float Warp::squareToBeckmannPdf(const Vector3f &m, float alpha) {
    throw NoriException("Warp::squareToBeckmannPdf() is not yet implemented!");
}

NORI_NAMESPACE_END

