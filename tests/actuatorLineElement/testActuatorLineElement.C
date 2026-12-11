#include "fvCFD.H"
#include "actuatorLineElement.H"
#include "unitConversion.H"

using namespace Foam;

class testElement : public fv::actuatorLineElement
{
public:
    testElement(const dictionary& properties, const fvMesh& mesh)
    :
        actuatorLineElement("testElement", properties, mesh, false)
    {}

    void project(volVectorField& field, const vector& force)
    {
        forceVector_ = force;
        applyForceField(field);
    }

    vector sample(const volVectorField& field)
    {
        planformNormal_ = -chordDirection_ ^ spanDirection_;
        planformNormal_ /= mag(planformNormal_);
        calculateInflowVelocity(field);
        return inflowVelocity_;
    }

    scalar evmCoefficient() const
    {
        return evmK_;
    }

    scalar evmDragCoefficient() const
    {
        return evmKCd_;
    }
};

void require(const bool condition, const char* message)
{
    if (!condition)
    {
        FatalErrorInFunction << message << exit(FatalError);
    }
}

vector integratedForce(const volVectorField& field)
{
    vector result(vector::zero);
    forAll(field, cellIndex)
    {
        result += field[cellIndex]*field.mesh().V()[cellIndex];
    }
    reduce(result, sumOp<vector>());
    return result;
}

int main(int argc, char *argv[])
{
    argList::addBoolOption("missingSamples", "Check rejection of an empty sampling circle");
    argList::addBoolOption("invalidSpan", "Check rejection of a zero element span");
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    mesh.tetBasePtIs();

    IOdictionary transportProperties
    (
        IOobject
        (
            "transportProperties", runTime.constant(), mesh,
            IOobject::MUST_READ, IOobject::NO_WRITE
        )
    );
    IOdictionary input
    (
        IOobject
        (
            "elementProperties", runTime.constant(), mesh,
            IOobject::MUST_READ, IOobject::NO_WRITE
        )
    );
    dictionary properties(input);
    const vector fluidVelocity(10, -2, 0);
    volVectorField velocity
    (
        IOobject("U", runTime.timeName(), mesh), mesh,
        dimensionedVector("uniform", dimVelocity, fluidVelocity)
    );
    volVectorField force
    (
        IOobject("force", runTime.timeName(), mesh), mesh,
        dimensionedVector("zero", dimAcceleration, vector::zero)
    );
    const dimensionedVector zeroForce("zero", dimAcceleration, vector::zero);
    const vector elementForce(2, -3, 1);

    if (args.found("missingSamples"))
    {
        properties.set("velocitySampleRadius", scalar(40));
        testElement element(properties, mesh);
        element.sample(velocity);
        FatalErrorInFunction << "Empty sampling circle was accepted" << exit(FatalError);
    }
    if (args.found("invalidSpan"))
    {
        properties.set("spanLength", scalar(0));
        testElement element(properties, mesh);
        element.project(force, elementForce);
        FatalErrorInFunction << "Zero element span was accepted" << exit(FatalError);
    }

    const vector directions[] = {vector(0, 0, 1), vector(0, 0, 2), vector(1, 2, 3)};
    const scalar spans[] = {0.01, 0.2, 0.6};
    for (const vector& direction : directions)
    {
        for (const scalar span : spans)
        {
            properties.set("spanDirection", direction);
            properties.set("spanLength", span);
            testElement element(properties, mesh);
            force = zeroForce;
            element.project(force, elementForce);
            require
            (
                mag(integratedForce(force) + elementForce) < 1e-5*mag(elementForce),
                "Planar projection does not conserve the element force"
            );
        }
    }

    properties = input;
    properties.set("spanLength", scalar(0.6));
    testElement wholeElement(properties, mesh);
    force = zeroForce;
    wholeElement.project(force, elementForce);
    const vectorField wholeForce(force.primitiveField());
    force = zeroForce;
    properties.set("spanLength", scalar(0.2));
    for (label segmentIndex = -1; segmentIndex <= 1; ++segmentIndex)
    {
        testElement segment(properties, mesh);
        segment.translate(vector(0, 0, 0.2*segmentIndex));
        segment.project(force, elementForce/3);
    }
    scalar splitError = 0;
    forAll(force, cellIndex)
    {
        splitError += mag(force[cellIndex] - wholeForce[cellIndex])*mesh.V()[cellIndex];
    }
    reduce(splitError, sumOp<scalar>());
    require(splitError < 1e-5*mag(elementForce), "Subdivision changes the projected line load");

    properties = input;
    testElement samplingElement(properties, mesh);
    require
    (
        mag(samplingElement.sample(velocity) - fluidVelocity) < 1e-10,
        "Integral sampling does not preserve a uniform velocity"
    );
    samplingElement.translate(vector(0.85, 0, 0));
    require
    (
        mag(samplingElement.sample(velocity) - fluidVelocity) < 1e-10,
        "Missing boundary samples contaminate the velocity average"
    );

    properties.set("velEvalType", word("EVM"));
    testElement evmElement(properties, mesh);
    const scalar expectedCoefficient = readScalar(input.lookup("expectedKevm"));
    const scalar expectedDragCoefficient = readScalar(input.lookup("expectedKevmCd"));
    require
    (
        mag(evmElement.evmCoefficient() - expectedCoefficient) < 1e-12
     && mag(evmElement.evmDragCoefficient() - expectedDragCoefficient) < 1e-12,
        "EVM coefficients do not match the configured values or defaults"
    );
    evmElement.calculateForce(velocity);
    const scalar rawAngle = radToDeg(Foam::atan2(-fluidVelocity.y(), fluidVelocity.x()));
    const scalar cellLength = 2.0/32;
    const scalar expectedAngle = rawAngle
       /(1 + 0.2/cellLength*0.1*(expectedCoefficient - expectedDragCoefficient*0.02));
    require
    (
        mag(evmElement.angleOfAttack() - expectedAngle) < 1e-3,
        "EVM angle correction does not solve the configured linear-polar equation"
    );

    Info<< "Actuator-line element regression checks passed" << endl;
    return 0;
}
