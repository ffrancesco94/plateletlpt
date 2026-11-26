// VTK includes
#include "vtkhelpers.h"
#include <vtkAppendFilter.h>
#include <vtkXMLUnstructuredGridReader.h>
#include <vtkXMLUnstructuredGridWriter.h>
#include <vtkEnSightGoldBinaryReader.h>
#include <vtkSmartPointer.h>
#include <vtkPointData.h>
#include <vtkCellDataToPointData.h>
#include <vtkGradientFilter.h>

// Interpolator
class EcmoPumpInterpolator : public UnstructuredPointInterpolator
{
public:
	EcmoPumpInterpolator() : hasRead_(false) { }

	// Copy constructor used by clone(): do not copy the (potentially huge)
	// field arrays, they are filled in by readData()
	EcmoPumpInterpolator(const EcmoPumpInterpolator & rhs) : UnstructuredPointInterpolator(rhs), hasRead_(false) { }

	void readData(std::string fileName) override
	{
		// Skip if this file is already loaded (happens e.g. when the end of
		// the file list is reached and files are repeated)
		if(hasRead_ && fileName == lastFileName_)
			return;

		std::string	cacheFileName = fileName.substr(0, fileName.find_last_of('.')) + ".dat";

		// Try to read the cache file
		bool cacheOk = false;
		{
			std::ifstream in(cacheFileName.c_str(), std::ios::binary);
			if(in.good()) {
				// Cache file was successfully opened
				std::cout << "   Cache file found, reading from " << cacheFileName << std::endl;
				try {
					// Read search tree
					this->readSearchTree(in);

					// Read point data
					read_from_stream(in, velocity_);
					read_from_stream(in, shearRate_);
					if (this->computeVorticity())
						read_from_stream(in, vorticity_);
					cacheOk = true;
				} catch(const std::exception & e) {
					std::cerr << "   Cache file " << cacheFileName << " could not be read (" << e.what()
					          << "), falling back to " << fileName << std::endl;
				}
				in.close();
			}
		}
		if( ! cacheOk) {
			// Read ensight data
			std::cout << "   Reading data" << std::endl;
			vtkSmartPointer<vtkXMLUnstructuredGridReader> reader = vtkSmartPointer<vtkXMLUnstructuredGridReader>::New();
			reader->SetFileName(fileName.c_str());
			reader->Update();

			//reader->GetOutput()->Print(std::cout);

			// Extract relevant blocks and merge to one dataset
			// std::cout << "   Merging blocks" << std::endl;
			// vtkSmartPointer<vtkAppendFilter> datasetMerger = vtkSmartPointer<vtkAppendFilter>::New();
			// datasetMerger->AddInputData(vtkhelpers::getBlockByName(reader->GetOutput(), "Rotating_region"));
			// datasetMerger->AddInputData(vtkhelpers::getBlockByName(reader->GetOutput(), "Static_region"));
			// datasetMerger->Update();
			// vtkUnstructuredGrid * ds;
			// if (this->computeVorticity()) {
			// // Compute vorticity on the fly, to be cached with velocity and shear
			// 	std::cout << "   Computing vorticity" << std::endl;
			// 	vtkSmartPointer<vtkGradientFilter> vorticityComputer = vtkSmartPointer<vtkGradientFilter>::New();
			// 	vorticityComputer->ComputeDivergenceOff();
			// 	vorticityComputer->FasterApproximationOn();
			// 	vorticityComputer->ComputeGradientOff();
			// 	vorticityComputer->ComputeVorticityOn();
			// 	vorticityComputer->SetInputData(datasetMerger->GetOutput());
			// 	vorticityComputer->SetInputScalars(0, "Velocity");
			// 	vorticityComputer->Update();

			// 	ds = vtkUnstructuredGrid::SafeDownCast(vorticityComputer->GetOutput());
			// 	// ds = vorticityComputer->GetOutput();
			// } else {
			// 	ds = datasetMerger->GetOutput();
			// }
			vtkUnstructuredGrid* ds = reader->GetOutput();

			// Resize containers
			std::cout << "   Copying data" << std::endl;
			size_t nPts = ds->GetNumberOfPoints();
			velocity_.resize(nPts, 3);
			shearRate_.resize(nPts, 6);
			vorticity_.resize(nPts, 3);
			std::cout << "   Resized containers" << std::endl;

			// Copy data
			velocity_ 		  = vtkhelpers::getFloatArray(ds->GetPointData(), "Velocity");
			std::cout << "   Copied velocity" << std::endl;
			shearRate_.col(0) = vtkhelpers::getFloatArray(ds->GetPointData(), "shearRateii");
			shearRate_.col(1) = vtkhelpers::getFloatArray(ds->GetPointData(), "shearRateij");
			shearRate_.col(2) = vtkhelpers::getFloatArray(ds->GetPointData(), "shearRateik");
			shearRate_.col(3) = vtkhelpers::getFloatArray(ds->GetPointData(), "shearRatejj");
			shearRate_.col(4) = vtkhelpers::getFloatArray(ds->GetPointData(), "shearRatejk");
			shearRate_.col(5) = vtkhelpers::getFloatArray(ds->GetPointData(), "shearRatekk");
			std::cout << "   Copied shear" << std::endl;
			if (this->computeVorticity())
				vorticity_		  = vtkhelpers::getFloatArray(ds->GetPointData(), "Vorticity");

			// Build search tree
			std::cout << "   Building search tree" << std::endl;
			this->buildSearchTree(ds->GetPoints());

			// Write to cache file
			std::cout << "   Saving to cache file" << std::endl;
			std::ofstream out(cacheFileName.c_str(), std::ios::binary);
			this->writeSearchTree(out);
			write_to_stream(out, velocity_);
			write_to_stream(out, shearRate_);
			if (this->computeVorticity())
				write_to_stream(out, vorticity_);
			out.close();
		}

		hasRead_ = true;
		lastFileName_ = fileName;
	}

	virtual bool hasData() const { return hasRead_; }

	virtual EcmoPumpInterpolator * clone()
	{
		return new EcmoPumpInterpolator(*this);
	}

	virtual bool interpolate(const Vector & position, Vector & velocity, Matrix & shear, Vector & vorticity)
	{
		// Get interpolation weights
		scalar searchRadiusGuess = 1e-4;
		scalar maxSearchRadius = 2e-3;
		std::vector<InterpolationWeight > weights;
		if(this->getInterpolationWeights(position, searchRadiusGuess, maxSearchRadius, weights)) {
			velocity.setZero();
			vorticity.setZero();
			shear.setZero();
	
			scalar weightSum = 0;
			for(auto weight : weights) {
				velocity += weight.weight * velocity_.row(weight.pointId);
				vorticity += weight.weight * vorticity_.row(weight.pointId);
				shear(0, 0) += weight.weight * shearRate_(weight.pointId, 0);
				shear(0, 1) += weight.weight * shearRate_(weight.pointId, 1);
				shear(0, 2) += weight.weight * shearRate_(weight.pointId, 2);
				shear(1, 1) += weight.weight * shearRate_(weight.pointId, 3);
				shear(1, 2) += weight.weight * shearRate_(weight.pointId, 4);
				shear(2, 2) += weight.weight * shearRate_(weight.pointId, 5);
				weightSum += weight.weight;
			}
			shear(1, 0) = shear(0, 1);
			shear(2, 0) = shear(0, 2);
			shear(2, 1) = shear(1, 2);

			shear /= weightSum;
			velocity /= weightSum;
			vorticity /= weightSum;
			return true;
		}

		// No data points within maxSearchRadius: the particle is outside the
		// fluid domain. Report failure so that the model can remove the particle
		// (falling back to the nearest neighbor here would keep escaped
		// particles alive and advect them indefinitely far outside the domain).
		std::cerr << "Interpolation failed at position " << position.transpose()
		          << " (no data points within max search radius)" << std::endl;
		return false;
	}

private:
	bool hasRead_;
	std::string lastFileName_;
	Eigen::Matrix<float, Eigen::Dynamic, 3> velocity_;
	Eigen::Matrix<float, Eigen::Dynamic, 6> shearRate_;
	Eigen::Matrix<float, Eigen::Dynamic, 3> vorticity_;
};
