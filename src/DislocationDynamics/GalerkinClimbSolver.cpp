/* This file is part of MoDELib, the Mechanics Of Defects Evolution Library.
 *
 *
 * MoDELib is distributed without any warranty under the
 * GNU General Public License (GPL) v2 <http://www.gnu.org/licenses/>.
 */

#ifndef model_GalerkinClimbSolver_cpp_
#define model_GalerkinClimbSolver_cpp_

#include <deque>


#include <ClusterDynamicsParameters.h>
#include <GalerkinClimbSolver.h>
#include <TerminalColors.h>
#include <EqualIteratorRange.h>

namespace model
{

    template <typename DislocationNetworkType>
    GalerkinClimbSolver<DislocationNetworkType>::GalerkinClimbSolver(const DislocationNetworkType& DN_in,const ClusterDynamics<dim>* const CD_in) :
    /* init */ DislocationClimbSolverBase<DislocationNetworkType>(DN_in,CD_in)
    {
        std::cout<<greenBoldColor<<"Creating GalerkinClimbSolver"<<defaultColor<<std::endl;
    }

    template <typename DislocationNetworkType>
    typename GalerkinClimbSolver<DislocationNetworkType>::ForceVectorMatrixType GalerkinClimbSolver<DislocationNetworkType>::clusterForceKernel(const int& k,const NetworkLinkType& fieldSegment) const
    {
        const Eigen::Matrix<double,1,mSize> deltaC(fieldSegment.quadraturePoint(k).cDD-fieldSegment.quadraturePoint(k).cCD);
        const double u(fieldSegment.quadraturePoint(k).abscissa);
        return  (ForceVectorMatrixType()<<(1.0-u)*deltaC,u*deltaC).finished();
    }

    template <typename DislocationNetworkType>
    typename GalerkinClimbSolver<DislocationNetworkType>::ForceVectorMatrixType GalerkinClimbSolver<DislocationNetworkType>::clusterForceVector(const NetworkLinkType& fieldSegment) const
    {
        ForceVectorMatrixType F(ForceVectorMatrixType::Zero());
        const auto bxt(fieldSegment.burgers().cross(fieldSegment.chord()));
        NetworkLinkType::QuadratureDynamicType::integrate(fieldSegment.quadraturePoints().size(),this,F,&GalerkinClimbSolver<DislocationNetworkType>::clusterForceKernel,fieldSegment);
        F.row(0)*=bxt.dot(fieldSegment.source->climbDirection());
        F.row(1)*=bxt.dot(fieldSegment.sink->climbDirection());
        return F;
    }

    template <typename DislocationNetworkType>
    typename GalerkinClimbSolver<DislocationNetworkType>::StiffnessMatrixType GalerkinClimbSolver<DislocationNetworkType>::clusterStiffnessKernel(const int& k,const NetworkLinkType& fieldSegment,const NetworkLinkType& sourceSegment) const
    {
        StiffnessMatrixType temp(StiffnessMatrixType::Zero());
        if(sourceSegment.grains().size() == 1)
        {
            const auto bxt(fieldSegment.burgers().cross(fieldSegment.chord()));
            const double u(fieldSegment.quadraturePoint(k).abscissa);
            const Eigen::Matrix<double,2,1> m(( Eigen::Matrix<double,2,1>()<<(1.0-u)*bxt.dot(fieldSegment.source->climbDirection()),
                                               /*                               */ u*bxt.dot(fieldSegment.sink->climbDirection())).finished());
            const auto sourceConcentratoinMatrices(sourceSegment.concentrationMatrices(fieldSegment.quadraturePoint(k).r,this->CD->cdp));
            for(int kc=0; kc < mSize; kc++)
            {
                temp.template block<2,2>(kc*2,0)+=m*sourceConcentratoinMatrices.row(kc);
            }
        }
        return temp;
    }

    template <typename DislocationNetworkType>
    typename GalerkinClimbSolver<DislocationNetworkType>::StiffnessMatrixType GalerkinClimbSolver<DislocationNetworkType>::clusterStiffnessMatrix(const NetworkLinkType& fieldSegment,const NetworkLinkType& sourceSegment) const
    {
        StiffnessMatrixType K(StiffnessMatrixType::Zero());
        NetworkLinkType::QuadratureDynamicType::integrate(fieldSegment.quadraturePoints().size(),this,K,&GalerkinClimbSolver<DislocationNetworkType>::clusterStiffnessKernel,fieldSegment,sourceSegment);
        return K;
    }


    template <typename DislocationNetworkType>
    void GalerkinClimbSolver<DislocationNetworkType>::computeClimbScalarVelocities()
    {
        std::cout<<", climbSolver "<<std::flush;
        computeClimbScalarVelocitiesBulk();
    }

    template <typename DislocationNetworkType>
    void GalerkinClimbSolver<DislocationNetworkType>::computeClimbScalarVelocitiesBulk()
    {
        const bool useLumpedSolver=bool(false);
        if(!useLumpedSolver)
        {
            std::vector<Eigen::VectorXd> Fc(mSize,Eigen::VectorXd::Zero(this->DN.networkNodes().size()));
            std::vector<std::vector<Eigen::Triplet<double>>> lhsT(mSize);
            for(const auto& fieldLink : this->DN.networkLinks())
            {
                if(   !fieldLink.second.lock()->hasZeroBurgers()
                   && fieldLink.second.lock()->isSessile()
                   && !fieldLink.second.lock()->isBoundarySegment()
                   && !fieldLink.second.lock()->isGrainBoundarySegment()
                   &&  fieldLink.second.lock()->chordLength()>FLT_EPSILON
                   )
                {
                    const size_t i0(fieldLink.second.lock()->source->gID());
                    const size_t i1(fieldLink.second.lock()->  sink->gID());
                    const ForceVectorMatrixType fc(clusterForceVector(*fieldLink.second.lock()));
                    for(int kc=0; kc<mSize; ++kc)
                    {
                        Fc[kc](i0)+=fc(0,kc);
                        Fc[kc](i1)+=fc(1,kc);
                    }
                    for(const auto& sourceLink : this->DN.networkLinks())
                    {
                        if(   !sourceLink.second.lock()->hasZeroBurgers()
                           && !sourceLink.second.lock()->isBoundarySegment()
                           && !sourceLink.second.lock()->isGrainBoundarySegment()
                           &&  sourceLink.second.lock()->chordLength()>FLT_EPSILON
                           )
                        {
                            const size_t j0(sourceLink.second.lock()->source->gID());
                            const size_t j1(sourceLink.second.lock()->  sink->gID());
                            const StiffnessMatrixType kcc(clusterStiffnessMatrix(*fieldLink.second.lock(),*sourceLink.second.lock()));
                            for(int kc=0; kc<mSize; ++kc)
                            {
                                const Eigen::Matrix<double,2,2> kccs(kcc.template block<2,2>(2*kc,0));
                                lhsT[kc].emplace_back(i0,j0,0.5*kccs(0,0));
                                lhsT[kc].emplace_back(i0,j1,0.5*kccs(0,1));
                                lhsT[kc].emplace_back(i1,j0,0.5*kccs(1,0));
                                lhsT[kc].emplace_back(i1,j1,0.5*kccs(1,1));

                                lhsT[kc].emplace_back(j0,i0,0.5*kccs(0,0));
                                lhsT[kc].emplace_back(j1,i0,0.5*kccs(0,1));
                                lhsT[kc].emplace_back(j0,i1,0.5*kccs(1,0));
                                lhsT[kc].emplace_back(j1,i1,0.5*kccs(1,1));

                                // lhsT[kc].emplace_back(i0,j0,kccs(0,0));
                                // lhsT[kc].emplace_back(i0,j1,kccs(0,1));
                                // lhsT[kc].emplace_back(i1,j0,kccs(1,0));
                                // lhsT[kc].emplace_back(i1,j1,kccs(1,1));
                            }
                        }
                    }
                }
            }

            std::vector<Eigen::Array<double,1,mSize>> nodeV(this->DN.networkNodes().size(),Eigen::Array<double,1,mSize>::Zero());
            for(int kc=0; kc<mSize; ++kc)
            {
                Eigen::SparseMatrix<double> Kcc(this->DN.networkNodes().size(),this->DN.networkNodes().size());
                Kcc.setFromTriplets(lhsT[kc].begin(),lhsT[kc].end());
                Kcc.makeCompressed();

                Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> ldltSolver;
                ldltSolver.compute(Kcc);
                Eigen::VectorXd vk(Eigen::VectorXd::Zero(this->DN.networkNodes().size()));
                if(ldltSolver.info()==Eigen::Success)
                {
                    vk=ldltSolver.solve(Fc[kc]);
                }
                else
                {
                    Eigen::SparseLU<Eigen::SparseMatrix<double>> luSolver;
                    luSolver.compute(Kcc);
                    if(luSolver.info()!=Eigen::Success)
                    {
                        throw std::runtime_error("GalerkinClimbSolver: full solver decomposition failed.");
                    }
                    vk=luSolver.solve(Fc[kc]);
                    if(luSolver.info()!=Eigen::Success)
                    {
                        throw std::runtime_error("GalerkinClimbSolver: full solver linear solve failed.");
                    }
                }
                for(size_t n=0; n<this->DN.networkNodes().size(); ++n)
                {
                    nodeV[n](kc)=vk(n);
                }
            }
            this->scalarVelocities().resize(this->DN.networkNodes().size(),Eigen::Array<double,1,mSize>::Zero());
            for(size_t k=0; k<this->DN.networkNodes().size();++k)
            {
                this->scalarVelocities()[k]=nodeV[k];
            }
            return;
        }

//        std::vector<std::vector<Eigen::Triplet<double>>> lhsT(mSize);
        std::vector<Eigen::VectorXd> Fc(mSize,Eigen::VectorXd::Zero(this->DN.networkNodes().size()));
        std::vector<Eigen::VectorXd> KKc(mSize,Eigen::VectorXd::Zero(this->DN.networkNodes().size()));
//        bool useLumpedSolver(true);
        
#ifdef _OPENMP
        const size_t nThreads(omp_get_max_threads());
//        std::vector<std::vector<std::vector<Eigen::Triplet<double>>>> lhsTV(nThreads,lhsT);
        std::vector<std::vector<Eigen::VectorXd>> KKcT(nThreads,KKc);
        std::vector<std::vector<Eigen::VectorXd>> FcT(nThreads,Fc);
        const EqualIteratorRange<typename DislocationNetworkType::NetworkLinkContainerType::const_iterator> eir(this->DN.networkLinks().begin(),this->DN.networkLinks().end(),nThreads);
#pragma omp parallel for
        for(size_t thread=0;thread<eir.size();++thread)
        {
            auto& Fc_ref(FcT[thread]);
            auto& KKc_ref(KKcT[thread]);
            for(auto fieldLinkIter=eir[thread].first;fieldLinkIter!=eir[thread].second;++fieldLinkIter)
//            for(const auto& fieldLink : this->DN.networkLinks())
            {// sum line-integral part of displacement field per segment
                const auto& fieldLink(*fieldLinkIter);
#else
                auto& Fc_ref(Fc);
                auto& KKc_ref(KKc);
                for(const auto& fieldLink : this->DN.networkLinks())
                {
#endif
////#pragma omp parallel for
//        for(size_t thread=0;thread< eir.size();++thread)
//        {
//            for(auto fieldLinkIter=eir[thread].first;fieldLinkIter!=eir[thread].second;++fieldLinkIter)
////            for(const auto& fieldLink : this->DN.networkLinks())
//            {// sum line-integral part of displacement field per segment
//                const auto& fieldLink(*fieldLinkIter);
                if(   !fieldLink.second.lock()->hasZeroBurgers()
                   && fieldLink.second.lock()->isSessile()
                   && !fieldLink.second.lock()->isBoundarySegment()
                   && !fieldLink.second.lock()->isGrainBoundarySegment()
                   &&  fieldLink.second.lock()->chordLength()>FLT_EPSILON
                   )
                {
                    const size_t i0(fieldLink.second.lock()->source->gID());
                    const size_t i1(fieldLink.second.lock()->  sink->gID());
                    
                    const ForceVectorMatrixType fc(clusterForceVector(*fieldLink.second.lock()));
                    for(int kc=0; kc<mSize; ++kc)
                    {
//#ifdef _OPENMP
//#pragma omp critical
//#endif
//                        {
                            Fc_ref[kc](i0)+=fc(0,kc);
                            Fc_ref[kc](i1)+=fc(1,kc);
//                        }
                    }
                    
                    for(const auto& sourceLink : this->DN.networkLinks())
                    {// sum line-integral part of displacement field per segment
                        if(   !sourceLink.second.lock()->hasZeroBurgers()
                           && !sourceLink.second.lock()->isBoundarySegment()
                           && !sourceLink.second.lock()->isGrainBoundarySegment()
                           &&  sourceLink.second.lock()->chordLength()>FLT_EPSILON
                           )
                        {
                            const size_t j0(sourceLink.second.lock()->source->gID());
                            const size_t j1(sourceLink.second.lock()->  sink->gID());
                            const StiffnessMatrixType kcc(clusterStiffnessMatrix(*fieldLink.second.lock(),*sourceLink.second.lock()));
                            
                            for(int kc=0; kc<mSize; ++kc)
                            {
                                const Eigen::Matrix<double,2,2> kccs(kcc.template block<2,2>(2*kc,0));
                                
//                                if(useLumpedSolver)
//                                {
//#ifdef _OPENMP
//#pragma omp critical
//#endif
//                                    {
                                        KKc_ref[kc](i0)+=0.5*kccs(0,0)+0.5*kccs(0,1);
                                        KKc_ref[kc](j0)+=0.5*kccs(0,0)+0.5*kccs(1,0);
                                        KKc_ref[kc](i1)+=0.5*kccs(1,0)+0.5*kccs(1,1);
                                        KKc_ref[kc](j1)+=0.5*kccs(0,1)+0.5*kccs(1,1);

                                        
                                        //lhsT[kc].emplace_back(i0,i0,0.5*kccs(0,0));
                                        //lhsT[kc].emplace_back(j0,j0,0.5*kccs(0,0));
                                        
                                        //lhsT[kc].emplace_back(i0,i0,0.5*kccs(0,1));
//                                        lhsT[kc].emplace_back(j1,j1,0.5*kccs(0,1));
                                        
//                                        lhsT[kc].emplace_back(i1,i1,0.5*kccs(1,0));
                                        //lhsT[kc].emplace_back(j0,j0,0.5*kccs(1,0));
                                        
  //                                      lhsT[kc].emplace_back(i1,i1,0.5*kccs(1,1));
//                                        lhsT[kc].emplace_back(j1,j1,0.5*kccs(1,1));
//                                    }
//                                }
//                                else
//                                {
//                                    const bool forceSym(true);// at the moment we need to symmtrize, since numerical intgration on fieldLink is not equivalent to analytical integration on sourceLink
//                                    if(forceSym)
//                                    {
//#ifdef _OPENMP
//#pragma omp critical
//#endif
//                                        {
//                                            lhsT[kc].emplace_back(i0,j0,0.5*kccs(0,0));
//                                            lhsT[kc].emplace_back(i0,j1,0.5*kccs(0,1));
//                                            lhsT[kc].emplace_back(i1,j0,0.5*kccs(1,0));
//                                            lhsT[kc].emplace_back(i1,j1,0.5*kccs(1,1));
//                                            
//                                            lhsT[kc].emplace_back(j0,i0,0.5*kccs(0,0));
//                                            lhsT[kc].emplace_back(j1,i0,0.5*kccs(0,1));
//                                            lhsT[kc].emplace_back(j0,i1,0.5*kccs(1,0));
//                                            lhsT[kc].emplace_back(j1,i1,0.5*kccs(1,1));
//                                        }
//                                    }
//                                    else
//                                    {
//#ifdef _OPENMP
//#pragma omp critical
//#endif
//                                        {
//                                            lhsT[kc].emplace_back(i0,j0,kccs(0,0));
//                                            lhsT[kc].emplace_back(i0,j1,kccs(0,1));
//                                            lhsT[kc].emplace_back(i1,j0,kccs(1,0));
//                                            lhsT[kc].emplace_back(i1,j1,kccs(1,1));
//                                        }
//                                    }
//                                }
                            }
                        }
                    }
                }
            }
#ifdef _OPENMP
        }
            for(size_t thread=0;thread< eir.size();++thread)
            {// recombine contributions of different threads
                for(int kc=0; kc<mSize; ++kc)
                {
                    Fc[kc]+=FcT[thread][kc];
                    KKc[kc]+=KKcT[thread][kc];
//                    lhsT[kc].insert(lhsT[kc].end(), lhsTV[thread][kc].begin(), lhsTV[thread][kc].end());
                }
            }
#endif
        
//        Eigen::SparseMatrix<double> Kcc(this->DN.networkNodes().size(),this->DN.networkNodes().size());
        std::vector<Eigen::Array<double,1,mSize>> nodeV(this->DN.networkNodes().size(),Eigen::Array<double,1,mSize>::Zero());
        
        for(int kc=0; kc<mSize; ++kc)
        {
//            Kcc.setFromTriplets(lhsT[kc].begin(),lhsT[kc].end());
            
//            if(size_t(Kcc.rows())!=this->DN.networkNodes().size() || size_t(Kcc.cols())!=this->DN.networkNodes().size())
//            {
//                throw std::runtime_error("the Stiffness Matrix size is not equal to the node size.");
//            }
            
//            if(useLumpedSolver)
//            {
//                Eigen::VectorXd Kccd(Kcc.diagonal());
                for (size_t n=0; n<this->DN.networkNodes().size(); n++)
                {
                    if(std::fabs(KKc[kc](n))>FLT_EPSILON)
                    {
                        nodeV[n](kc)=Fc[kc](n)/KKc[kc](n);
                    }
                }
//            }
//            else
//            {
//                throw std::runtime_error("GalerkinClimbSolver: only the lumped solver is implemented.");
//            }
        }

        this->scalarVelocities().resize(this->DN.networkNodes().size(),Eigen::Array<double,1,mSize>::Zero());
        for(size_t k=0; k<this->DN.networkNodes().size();++k)
        {
            this->scalarVelocities()[k]=nodeV[k];
        }
    }

    template <typename DislocationNetworkType>
    Eigen::VectorXd GalerkinClimbSolver<DislocationNetworkType>::getNodeVelocitiesBulk() const
    {
        Eigen::VectorXd nodeVelocities(Eigen::VectorXd::Zero(this->DN.networkNodes().size()*dim));
        size_t k=0;
        for(auto& node: this->DN.networkNodes())
        {
            const double vScalarTotal(-1.0*(this->scalarVelocities()[k]*this->CD->cdp.msVector/this->CD->cdp.msVector.abs()).matrix().sum());
            nodeVelocities.template segment<dim>(k*dim)= vScalarTotal*node.second.lock()->climbDirection();
            k++;
        }
        return nodeVelocities;
    }


    /****************************************************/
    /*      Pipe diffusion      */
    template <typename DislocationNetworkType>
    typename GalerkinClimbSolver<DislocationNetworkType>::SelfClimbVelocityMatrixType GalerkinClimbSolver<DislocationNetworkType>::nodalSelfClimbVelocityKernel(const int& k,const NetworkLinkType& fieldSegment) const
    {   
        std::map<int, Eigen::Vector3d> uniqueNodeDirectionMap =GetNodeDirectionMap();
        const double u(fieldSegment.quadraturePoint(k).abscissa);
        const int iA(fieldSegment.source->gID());
        const int iB(fieldSegment.sink->gID());
        const Eigen::Vector3d nA(uniqueNodeDirectionMap[iA]);
        const Eigen::Vector3d nB(uniqueNodeDirectionMap[iB]);

        // count length
        return  (SelfClimbVelocityMatrixType()<<(1.0-u)*fieldSegment.chordLength()*fieldSegment.quadraturePoint(k).selfClimbV.dot(nA), u*fieldSegment.chordLength()*fieldSegment.quadraturePoint(k).selfClimbV.dot(nB)).finished();
    }

    template <typename DislocationNetworkType>
    typename GalerkinClimbSolver<DislocationNetworkType>::SelfClimbVelocityMatrixType GalerkinClimbSolver<DislocationNetworkType>::nodalSelfClimbVelocityVector(const NetworkLinkType& fieldSegment) const
    {
        SelfClimbVelocityMatrixType F(SelfClimbVelocityMatrixType::Zero());
        NetworkLinkType::QuadratureDynamicType::integrate(fieldSegment.quadraturePoints().size(),this,F,&GalerkinClimbSolver<DislocationNetworkType>::nodalSelfClimbVelocityKernel,fieldSegment);
        return F;
    }

    template <typename DislocationNetworkType> 
    typename GalerkinClimbSolver<DislocationNetworkType>::SelfClimbStiffnessMatrixType GalerkinClimbSolver<DislocationNetworkType>::nodalSelfClimbStiffnessMatrix(const NetworkLinkType& fieldSegment) const
    {
        std::map<int, Eigen::Vector3d> uniqueNodeDirectionMap =GetNodeDirectionMap();
        const int iA(fieldSegment.source->gID());
        const int iB(fieldSegment.sink->gID());
        const Eigen::Vector3d nA(uniqueNodeDirectionMap[iA]);
        const Eigen::Vector3d nB(uniqueNodeDirectionMap[iB]);
        const Eigen::Vector3d txb(fieldSegment.chord().normalized().cross(fieldSegment.burgers()).normalized());

        const double a = txb.dot(nA);
        const double b = txb.dot(nB);

        Eigen::Matrix<double, 2, 2> temp;
        temp << 1.0 / 3.0 * a * a, 1.0 / 6.0 * a * b,
                1.0 / 6.0 * a * b, 1.0 / 3.0 * b * b;

        SelfClimbStiffnessMatrixType K(SelfClimbStiffnessMatrixType::Zero());
        for(int kc=0; kc < mSize; kc++)
        {
            // count length
            K.template block<2,2>(kc*2,0)+= fieldSegment.chordLength()*temp;
        }
        return K;
    }


    // cubic Hermite polynomial
    template <typename DislocationNetworkType>
    Eigen::Matrix<double,1,4> GalerkinClimbSolver<DislocationNetworkType>::generateConVector(const double& u) const
    {
        const double u2 = u * u;
        const double u3 = u2 * u;
        return Eigen::Matrix<double,1,4>(2.0*u3 - 3.0*u2 + 1.0,  // source u=0
                                        -2.0*u3 + 3.0*u2,        // sink u=1
                                        -1.0*(u3 - 2.0*u2 + u),  // source flux jL/D(u=0)
                                        -1.0*(u3 - u2));         // sink flux jL/D(u=1)
    }

    template <typename DislocationNetworkType>
    Eigen::Matrix<double,1,4> GalerkinClimbSolver<DislocationNetworkType>::generateConDoubleGradientVector(const double& u) const
    {
        return Eigen::Matrix<double,1,4>(12.0*u - 6.0,   // source u=0
                                        -12.0*u + 6.0,  // sink u=1
                                        -1.0*(6.0*u - 4.0), // source flux jL/D(u=0)
                                        -1.0*(6.0*u - 2.0)); // sink flux jL/D(u=1)
    }

    // Obtain the uniquenodes connecting real segments and build map between nodeID and assembling sequence
    template <typename DislocationNetworkType>
    std::unordered_map<int, int> GalerkinClimbSolver<DislocationNetworkType>::NodeSequenceMap() const
    {
        std::unordered_map<int, int> nodeMap;
        size_t realnodesize =0 ;
        for (const auto& node : this->DN.networkNodes())
        {
            int isrealnode = 0;
            for (const auto &neighbor : node.second.lock()->neighbors())
            {
                if(    !std::get<1>(neighbor.second)->hasZeroBurgers()
                    &&  std::get<1>(neighbor.second)->isSessile()
                    && !std::get<1>(neighbor.second)->isBoundarySegment()
                    && !std::get<1>(neighbor.second)->isGrainBoundarySegment()
                    &&  std::get<1>(neighbor.second)->chordLength()>FLT_EPSILON)
                    {
                        isrealnode = 1;
                    }
            }
            if (isrealnode)
            {
                nodeMap[node.second.lock()->sID] = realnodesize;
                realnodesize++;
            }
        }
        
        return nodeMap;
    }


    // Assign the nodal direction for unique nodes
    template <typename DislocationNetworkType>
    std::map<int, Eigen::Vector3d> GalerkinClimbSolver<DislocationNetworkType>::GetNodeDirectionMap() const
    {
        std::map<int, Eigen::Vector3d> NodalDirectionMap;

        // size_t realnodesize =0;
        for (const auto& node : this->DN.networkNodes())
        {
            int isrealnode = 0;
            Eigen::Vector3d direction(0.0, 0.0, 0.0);
            for (const auto &neighbor : node.second.lock()->neighbors())
            {
                if(    !std::get<1>(neighbor.second)->hasZeroBurgers()
                    &&  std::get<1>(neighbor.second)->isSessile()
                    && !std::get<1>(neighbor.second)->isBoundarySegment()
                    && !std::get<1>(neighbor.second)->isGrainBoundarySegment()
                    &&  std::get<1>(neighbor.second)->chordLength()>FLT_EPSILON)
                    {
                        isrealnode = 1;
                        const auto txb = std::get<1>(neighbor.second)->chord().normalized().cross(std::get<1>(neighbor.second)->burgers());
                        direction += txb.normalized() * std::get<1>(neighbor.second)->chordLength();
                        // std::cout<< "chordlength()="<<std::get<1>(neighbor.second)->chordLength()<<"; norm="<<std::get<1>(neighbor.second)->chord().norm()<<std::endl;
                    }
            }
            if (isrealnode)
            {
                NodalDirectionMap[node.second.lock()->sID] = direction.normalized();
                // std::cout << "Node ID: " << node.second.lock()->sID << ", Direction: " << direction.normalized().transpose() << std::endl;
                // realnodesize++;
            }
        }
        return NodalDirectionMap;
    }
    
    // Obtain the unique segments without boundary or zeroBurgers ones, and build map between linkID and assembling sequence
    template <typename DislocationNetworkType>
    std::unordered_map<int, int> GalerkinClimbSolver<DislocationNetworkType>::LinkSequenceMap() const
    {
        std::unordered_map<int, int> linkMap;
        size_t realSegmentSize=0;
        for(const auto& links : this->DN.networkLinks())
        {
            if(    !links.second.lock()->hasZeroBurgers()
                &&  links.second.lock()->isSessile()
                && !links.second.lock()->isBoundarySegment()
                && !links.second.lock()->isGrainBoundarySegment()
                &&  links.second.lock()->chordLength()>FLT_EPSILON)
                {
                    linkMap[links.second.lock()->sID] = realSegmentSize;
                    realSegmentSize++;
                }
        }
        return linkMap;
    }

    template <typename DislocationNetworkType>
    Eigen::VectorXd GalerkinClimbSolver<DislocationNetworkType>::solveGlobalConcentrationCoefficient() const
    {
        std::unordered_map<int, int> uniquenodeMap = NodeSequenceMap();
        std::unordered_map<int, int> uniquelinkMap = LinkSequenceMap();
        int realnodesize = NodeSequenceMap().size();
        int realSegmentSize = LinkSequenceMap().size();
        // dOmegaV for vacacny
        double dOmegav = 0.0;
        auto vposition = std::find_if(this->CD->cdp.msVector.begin(), this->CD->cdp.msVector.end(), [](int x) { return x == -1; });
        if (vposition != this->CD->cdp.msVector.end()) 
        {
            size_t vindex = std::distance(this->CD->cdp.msVector.begin(), vposition);
            dOmegav = this->CD->cdp.msRelRelaxVol[vindex];
            std::cout<<"vindex = "<<vindex<<", dOmegav for vacancy ="<< dOmegav << std::endl;
        } 
        else 
        {
            std::cout <<magentaColor << "warning: No -1 found in msVector." << std::endl;
        }

        // assembled Global matrix
        Eigen::MatrixXd globalStiffnessMatrix=Eigen::MatrixXd::Zero(2*realSegmentSize + realnodesize, 2*realSegmentSize + realnodesize);
        Eigen::MatrixXd ConstrainedMatrix = Eigen::MatrixXd::Zero(realnodesize, 2*realSegmentSize + realnodesize);
        Eigen::VectorXd globalConVector = Eigen::VectorXd::Zero(2*realSegmentSize + realnodesize);

        for(const auto& links : this->DN.networkLinks())
        {
            if(    !links.second.lock()->hasZeroBurgers()
                &&  links.second.lock()->isSessile()
                && !links.second.lock()->isBoundarySegment()
                && !links.second.lock()->isGrainBoundarySegment()
                &&  links.second.lock()->chordLength()>FLT_EPSILON)
                {
                    const size_t qpointSize = links.second.lock()->quadraturePoints().size();
                    Eigen::MatrixXd qPointShapeMatrix = Eigen::MatrixXd::Zero(4, qpointSize);  
                    Eigen::VectorXd qPointConVector = Eigen::VectorXd::Zero(qpointSize);

                    for(size_t q = 0; q < qpointSize; ++q)
                    {
                        const auto& qPoint(links.second.lock()->quadraturePoints()[q]);
                        // const double stressTrace(qPoint.stress.trace());
                        // const double c0(exp(-(this->CD->cdp.Ufc + stressTrace*dOmegav*this->DN.ddBase.poly.Omega/3.0)/this->DN.ddBase.poly.kB/this->DN.ddBase.poly.T));
                        // const VectorDim pkF(qPoint.pkForce);
                        // const VectorDim b(links.second.lock()->burgers());
                        // const VectorDim t(qPoint.rl);
                        // // std::cout<<"b="<<b.transpose()<<"; t="<<t.transpose()<<std::endl;
                        // const VectorDim bxt(b.cross(t));
                        // const double temp(this->DN.ddBase.poly.Omega*pkF.dot(bxt)/this->DN.ddBase.poly.kB/this->DN.ddBase.poly.T/bxt.norm()/bxt.norm());
                        // const double cd(( c0*std::exp(temp) ) / ( 1 + c0*std::exp(temp) ));
                        // qPointConVector(q) = cd;
                        qPointConVector(q) = qPoint.concentrationV.norm();
                        qPointShapeMatrix.col(q) = generateConVector(qPoint.abscissa).transpose();
                        // std::cout<<qPoint.sourceID<<"->"<<qPoint.sinkID<<std::setprecision(15)<<": qPoint.cd = "<<cd<<"; c0="<<c0<<std::endl;
                        // std::cout<<std::setprecision(15)<<"pkF="<<pkF.transpose()<<"; position"<<qPoint.r.transpose()<<"; ufc="<<this->CD->cdp.Ufc<<"; dOmegav="<<dOmegav<<"; stressTrace="<<stressTrace<<"; Omega="<<this->DN.ddBase.poly.Omega<<std::endl;
                    }
                    
                    const auto& qPoint(links.second.lock()->quadraturePoints()[qpointSize-1]);
                    int sourceID = qPoint.sourceID;
                    int sinkID = qPoint.sinkID;
                    int linkID = links.second.lock()->sID;
                    // std::cout<<"sourceID="<<sourceID<<"; sinkID="<<sinkID<<std::endl;
                    
                    //coefficient matrix
                    Eigen::Matrix<double,4,4> LocalStiffnessMatrix = qPointShapeMatrix * qPointShapeMatrix.transpose();
                    //right column
                    Eigen::MatrixXd LocalConVector  = qPointShapeMatrix * qPointConVector;


                    /*      assemble the local coefficient matrix and the right vector      */
                    //sequence for assembling, concentration at each node + flux at the two ends in each segment  
                    Eigen::VectorXd assembleSequence(4);
                    assembleSequence << uniquenodeMap[sourceID], uniquenodeMap[sinkID], realnodesize + 2*uniquelinkMap[linkID], realnodesize + 2*uniquelinkMap[linkID] + 1;

                    //assemble the local coefficient matrix and the right vector according the sequence: 
                    //c_A, c_B, c_C,..,j_AB_source, j_AB_sink, j_BC_source, j_BC_sink,....
                    for (size_t row=0; row<4; row++)
                    {
                        for (size_t col=0; col<4; col++)
                        {
                            globalStiffnessMatrix.coeffRef(assembleSequence(row),assembleSequence(col)) += LocalStiffnessMatrix(row,col);
                        }
                        globalConVector.coeffRef(assembleSequence(row)) +=  LocalConVector(row,0);
                    }

                    /*      assemble the constraint matrix      */
                    ConstrainedMatrix.coeffRef(uniquenodeMap[sourceID],assembleSequence(2)) = 1.0/links.second.lock()->chordLength();
                    ConstrainedMatrix.coeffRef(uniquenodeMap[sinkID],assembleSequence(3)) = -1.0/links.second.lock()->chordLength();
                }

        }

        // solve the GlobalMatrix with the GLobalConstraint, fit cubic Hermite polynomial of core concentration.
        // build equation Ax = b
        Eigen::MatrixXd tempMatrix = Eigen::MatrixXd::Zero(2*realSegmentSize+2*realnodesize, 2*realSegmentSize+2*realnodesize);
        tempMatrix.block(0, 0, 2*realSegmentSize+realnodesize, 2*realSegmentSize+realnodesize) = globalStiffnessMatrix;
        tempMatrix.block(2*realSegmentSize+realnodesize, 0, realnodesize, 2*realSegmentSize+realnodesize) = ConstrainedMatrix;
        tempMatrix.block(0, 2*realSegmentSize+realnodesize, 2*realSegmentSize+realnodesize, realnodesize) = ConstrainedMatrix.transpose();
        
        //METHOD: minimum residual method
        Eigen::MINRES<Eigen::SparseMatrix<double>, Eigen::Lower | Eigen::Upper> minres; 
        
        typedef Eigen::SparseMatrix<double> SparseMatrixType;
        SparseMatrixType A = tempMatrix.sparseView();
        Eigen::VectorXd b = Eigen::VectorXd::Zero(2*realSegmentSize+2*realnodesize);
        
        std::copy(globalConVector.begin(), globalConVector.end(), b.begin());
    
        minres.setMaxIterations(1000000);  
        minres.setTolerance(1e-25); 

        // solve equation Ax = b
        minres.compute(A);
        Eigen::VectorXd globalConcentrationCoef = minres.solve(b);

        // std::cout<<std::setprecision(5)<<std::scientific<<"A="<<A<<std::endl;
        // std::cout<<std::setprecision(5)<<std::scientific<<"b="<<b<<std::endl;

        if (minres.info() != Eigen::Success) {
            std::cerr << "Failed to fit the cubic Hermite polynomial of core concentration." << std::endl;
            // make velocity be zero then to have further evolution
            return Eigen::VectorXd::Zero(this->DN.networkNodes().size()*dim);
        }
        // std::cout << "Solution [x]:\n" <<std::setprecision(5)<<std::scientific<< globalConcentrationCoef << std::endl;

        return globalConcentrationCoef;
    }
    
    template <typename DislocationNetworkType>
    void GalerkinClimbSolver<DislocationNetworkType>::calculateSelfClimbVelocity() const
    {
        Eigen::VectorXd globalConcentrationCoefficient = solveGlobalConcentrationCoefficient(); //!!! only use one, rewrite Eigen::Matrix<double,1,mSize>
    	
        size_t vindex = 0;
        auto vposition = std::find_if(this->CD->cdp.msVector.begin(), this->CD->cdp.msVector.end(), [](int x) { return x == -1; });
        if (vposition != this->CD->cdp.msVector.end()) 
        {
            size_t vindex = std::distance(this->CD->cdp.msVector.begin(), vposition);
        } 
        else 
        {
            std::cout <<magentaColor << "warning: No -1 found in msVector." << std::endl;
        }
     

        for(const auto& Link : this->DN.networkLinks())
        {
            if(    !Link.second.lock()->hasZeroBurgers()
                &&  Link.second.lock()->isSessile()
                && !Link.second.lock()->isBoundarySegment()
                && !Link.second.lock()->isGrainBoundarySegment()
                &&  Link.second.lock()->chordLength()>FLT_EPSILON)
                {
                    const double LinkLength = Link.second.lock()->chordLength();
                	const size_t qpointSize = Link.second.lock()->quadraturePoints().size();
                    const auto txb(Link.second.lock()->chord().normalized().cross(Link.second.lock()->burgers()));
                    for(size_t q = 0; q < qpointSize; ++q)
                    {
                        auto& qPoint(Link.second.lock()->quadraturePoints()[q]);
                        int sourceID = qPoint.sourceID;
                        int sinkID = qPoint.sinkID;
                        int linkID = Link.second.lock()->sID;

                        std::unordered_map<int, int> uniquenodeMap = NodeSequenceMap();
                        std::unordered_map<int, int> uniquelinkMap = LinkSequenceMap();
                        int realnodesize = NodeSequenceMap().size();

                        Eigen::Vector<int,4> assembleSequence(4);
                        assembleSequence << uniquenodeMap[sourceID], uniquenodeMap[sinkID], realnodesize + 2*uniquelinkMap[linkID], realnodesize + 2*uniquelinkMap[linkID] + 1;

                        // from global solution to local solution
                        Eigen::Matrix<double,4,1> localConcentrationCoefficient;
                        for(size_t row=0; row<4; row++)
                        {
                            localConcentrationCoefficient(row,0) = globalConcentrationCoefficient(assembleSequence(row));
                        }
                        // std::cout<<"localConcentrationCoefficient = "<<localConcentrationCoefficient<<std::endl;

                        double ac(std::pow(this->DN.ddBase.poly.b, 2)); // ac = b^2, the area of the dislocation core
                        Eigen::Matrix<double,1,4> qPointDoubleGradientVector = this->CD->cdp.Dc*ac*generateConDoubleGradientVector(qPoint.abscissa)/LinkLength/LinkLength/txb.norm(); 
                        const VectorDim selfClimbV = (qPointDoubleGradientVector.dot(localConcentrationCoefficient)) * txb.normalized(); 
                        

                        const double Fitvalue = generateConVector(qPoint.abscissa).dot(localConcentrationCoefficient);
                        const VectorDim concentrationVFit = Fitvalue*txb.normalized();

                        qPoint.setselfClimbV(selfClimbV,vindex,concentrationVFit);
                        // std::cout<<"link"<<sourceID<<"->"<<sinkID<<"selfClimbV="<<selfClimbV.transpose()<<std::endl;
                    }
			    }
        }
    }

    // To compare with Liu's work, change the velocity from vector to scalar 
    // F. Liu, A.C.F. Cocks and E. Tarleton / Journal of the Mechanics and Physics of Solids 135 (2020) 103783
    template <typename DislocationNetworkType>
    Eigen::VectorXd GalerkinClimbSolver<DislocationNetworkType>::getNodeVelocitiesPipe() const
    {
        calculateSelfClimbVelocity();
        std::vector<std::vector<Eigen::Triplet<double>>> lhsT(mSize);
        std::vector<Eigen::VectorXd> Fc(mSize,Eigen::VectorXd::Zero(this->DN.networkNodes().size()));
        // bool useLumpedSolver(true);
        bool useLumpedSolver(false);

        for(const auto& fieldLink : this->DN.networkLinks())
        {
            if(    !fieldLink.second.lock()->hasZeroBurgers()
                &&  fieldLink.second.lock()->isSessile()
                && !fieldLink.second.lock()->isBoundarySegment()
                && !fieldLink.second.lock()->isGrainBoundarySegment()
                &&  fieldLink.second.lock()->chordLength()>FLT_EPSILON)
                {   
                    const size_t i0(fieldLink.second.lock()->source->gID());
                    const size_t i1(fieldLink.second.lock()->  sink->gID());
                    
                    const SelfClimbVelocityMatrixType fc(nodalSelfClimbVelocityVector(*fieldLink.second.lock()));

                    for(int kc=0; kc<mSize; ++kc)
                    {                        
                        Fc[kc](i0)+=fc(0,kc);
                        Fc[kc](i1)+=fc(1,kc);
                    }

                    
                    const SelfClimbStiffnessMatrixType kcc(nodalSelfClimbStiffnessMatrix(*fieldLink.second.lock()));

                    for(int kc=0; kc<mSize; ++kc)
                    {
                        const Eigen::Matrix<double,2,2> kccs(0.5*(kcc.template block<2,2>(2*kc,0) + kcc.template block<2,2>(2*kc,0).transpose())); 
                        
                        if(useLumpedSolver)
                        {
                            lhsT[kc].emplace_back(i0,i0,kccs(0,0));
                            lhsT[kc].emplace_back(i0,i0,kccs(0,1));
                            lhsT[kc].emplace_back(i1,i1,kccs(1,0));
                            lhsT[kc].emplace_back(i1,i1,kccs(1,1));

                        }
                        else
                        {
                            lhsT[kc].emplace_back(i0,i0,kccs(0,0));
                            lhsT[kc].emplace_back(i0,i1,kccs(0,1));
                            lhsT[kc].emplace_back(i1,i0,kccs(1,0));
                            lhsT[kc].emplace_back(i1,i1,kccs(1,1));
                        }
                           
                    }
    
                }

        }

        Eigen::SparseMatrix<double> Kcc(this->DN.networkNodes().size(),this->DN.networkNodes().size());
        std::vector<Eigen::Array<double,dim,mSize>> nodeV(this->DN.networkNodes().size(),Eigen::Array<double,dim,mSize>::Zero());
        std::map<int, Eigen::Vector3d> uniqueNodeDirectionMap =GetNodeDirectionMap();

        for(int kc=0; kc<mSize; ++kc)
        {
            Kcc.setFromTriplets(lhsT[kc].begin(),lhsT[kc].end());
            
           
            if(size_t(Kcc.rows())!=this->DN.networkNodes().size() || size_t(Kcc.cols())!=this->DN.networkNodes().size())
            {
                throw std::runtime_error("the Stiffness Matrix size is not equal to the node size.");
            }

            if(useLumpedSolver)
            {
                Eigen::VectorXd Kccd(Kcc.diagonal());
                for (size_t n=0; n<this->DN.networkNodes().size(); n++)
                {
                    // const int nodeID = this->DN.networkNodes()[n]->gID();
                    const Eigen::Vector3d& direction = uniqueNodeDirectionMap.at(n);

                    for(int dI=0;dI<dim;dI++)
                    {
                        if(std::fabs(Kccd(n))>FLT_EPSILON)
                        {
                            nodeV[n](dI,kc)=Fc[kc](n)/Kccd(n)*direction(dI);
                        }
                    }
                }
            }
            else
            {
                std::cout<<"not lumperSolver"<<std::endl;
                Eigen::MINRES<Eigen::SparseMatrix<double>, Eigen::Lower | Eigen::Upper> minres; 
                minres.setMaxIterations(1000000);  
                minres.setTolerance(1e-25); 
                minres.compute(Kcc);
                Eigen::VectorXd velocity = minres.solve(Fc[kc]);

                for (size_t n=0; n<this->DN.networkNodes().size(); n++)
                {
                    // const int nodeID = this->DN.networkNodes()[n]->gID();
                    const Eigen::Vector3d& direction = uniqueNodeDirectionMap.at(n);

                    for(int dI=0;dI<dim;dI++)
                    {
                        nodeV[n](dI,kc)=velocity(n)*direction(dI);
                    }
                }
            }
        }

        Eigen::VectorXd nodeVelocities(Eigen::VectorXd::Zero(this->DN.networkNodes().size()*dim));
        size_t k=0;
        for(auto& node: this->DN.networkNodes())
        {   
            const Eigen::Array<double,3,mSize> msVectorSymbol((this->CD->cdp.msVector/this->CD->cdp.msVector.abs()).replicate(3,1));
            nodeVelocities.template segment<dim>(k*dim)= -1.0*(nodeV[k]*msVectorSymbol).rowwise().sum(); 
            // std::cout<<"nodeV[k]="<<nodeV[k]<<std::endl;
            k++;
        }
        // std::cout<<std::setprecision(5)<<"nodeVelocities=\n"<<nodeVelocities<<std::endl;
        // std::cout<<std::setprecision(15)<<"nodeVelocities=\n"<<nodeVelocities.template block<3,1>(0,0)<<std::endl;

        
        return nodeVelocities;
    }


    template <typename DislocationNetworkType>
    Eigen::VectorXd GalerkinClimbSolver<DislocationNetworkType>::getNodeVelocities() const
    {
        // return getNodeVelocitiesBulk()+getNodeVelocitiesPipe();
        return getNodeVelocitiesPipe();
        // return getNodeVelocitiesBulk();
    }

    template class GalerkinClimbSolver<DislocationNetwork<3>>;

}
#endif
