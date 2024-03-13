#include <algorithm>
#include <iomanip>
#include <stdlib.h>
#include <iostream>
#include <fstream>

#include "TROOT.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TFile.h"
#include "TChain.h"
#include "TList.h"
#include "TTree.h"
#include "TH1F.h"
#include "TF1.h"
#include "TH1D.h"
#include "TH2F.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TLegend.h"
#include "TProfile.h"
#include "TLatex.h"
#include "TGraphErrors.h"
#include "TGraphAsymmErrors.h"
#include "TGaxis.h"
#include "TString.h"
#include "TExec.h"

#include "quickPlot.C"

struct myPlot1D{
  unsigned nPlots;
  std::vector<std::string> varNum;
  std::vector<std::string> varDen;
  std::vector<std::string> leglabel;
  std::string varSave;
  std::string histTitle;
  unsigned nBins;
  double binMin;
  double binMax;
  unsigned logy;
  std::string drawOpt;
  bool doReso;
};

struct myPlot2D{
  std::string varX;
  std::string varY;
  std::string varSave;
  std::string histTitle;
  unsigned nBinsX;
  double binMinX;
  double binMaxX;
  unsigned nBinsY;
  double binMinY;
  double binMaxY;
  unsigned logx;
  unsigned logy;
  unsigned logz;
  std::string drawOpt;
};


std::vector<myPlot1D> makeAllPlots(){

  std::string fileName = "valList.dat";

  std::vector<myPlot1D> lVec;
  std::ifstream infile(fileName);
  if (!infile.is_open()){
    std::cout << " -- file " << fileName << " not found." << std::endl;
    return lVec;
  }
  
  unsigned counter = 0;
  while(!infile.eof()){
    myPlot1D aPlot;
    aPlot.nPlots = 0;
    infile>>aPlot.nPlots;
    std::string tmpStr;
    for (unsigned i(0); i<aPlot.nPlots;++i){
      infile>>tmpStr;
      aPlot.varNum.push_back(tmpStr);
      infile>>tmpStr;
      aPlot.varDen.push_back(tmpStr);
      if (aPlot.nPlots>1){
	infile>>tmpStr;
	aPlot.leglabel.push_back(tmpStr);
      }
    }
    infile>>aPlot.varSave>>aPlot.histTitle>>aPlot.nBins>>aPlot.binMin>>aPlot.binMax>>aPlot.logy>>aPlot.drawOpt>>aPlot.doReso;
    if (aPlot.nPlots>0 && aPlot.varNum[0].find("#")==aPlot.varNum[0].npos){
      lVec.push_back(aPlot);
      std::cout << " -- Adding plot " << aPlot.varSave << std::endl;
    }
    else {
      std::cout << " -- Skipping plot " << aPlot.varSave << std::endl;
    }
    counter++;
    if (counter > 100) break;
  }
  
  std::cout << " -- Found " << lVec.size() << " elements in file " << fileName << std::endl;
  return lVec;
};


std::vector<myPlot2D> makeAll2DPlots(){

  std::string fileName = "valList2D.dat";

  std::vector<myPlot2D> lVec;
  std::ifstream infile(fileName);
  if (!infile.is_open()){
    std::cout << " -- file " << fileName << " not found." << std::endl;
    return lVec;
  }
  
  unsigned counter = 0;
  while(!infile.eof()){
    myPlot2D aPlot;
    infile>>aPlot.varY>>aPlot.varX>>aPlot.varSave>>aPlot.histTitle>>aPlot.nBinsX>>aPlot.binMinX>>aPlot.binMaxX>>aPlot.nBinsY>>aPlot.binMinY>>aPlot.binMaxY>>aPlot.logx>>aPlot.logy>>aPlot.logz>>aPlot.drawOpt;
    if (aPlot.varY.size()>0 && aPlot.varY.find("#")==aPlot.varY.npos){
      lVec.push_back(aPlot);
      std::cout << " -- Adding plot " << aPlot.varSave << std::endl;
    }
    else {
      std::cout << " -- Skipping plot " << aPlot.varSave << std::endl;
    }
    counter++;
    if (counter > 100) break;
  }
  
  std::cout << " -- Found " << lVec.size() << " elements in file " << fileName << std::endl;
  return lVec;
};


void overlayPlots(const std::vector<TH1F *> & htmp,
		  myPlot1D & aPlot,
		  const double minY,
		  const double maxY,
		  //const std::vector<std::string> & leglabel,
		  TCanvas* & myc,
		  std::string plotDir,
		  char* buf,
		  //std::string varShort,
		  std::string cut,
		  std::string cutShort,
		  //const bool doLogy,
		  std::string drawOption){

  const std::vector<std::string> & leglabel = aPlot.leglabel;
  const bool doLogy = aPlot.logy;
  std::string varShort = aPlot.varSave;

  myc->cd();
  //gStyle->SetOptStat("eMRuo");
  gStyle->SetOptStat(0);
  gPad->SetLogy(doLogy);
  const unsigned nP = htmp.size();

  TLegend *leg = new TLegend(0.3,0.9,0.99,0.99);
  leg->SetNColumns(2);
  bool isFirst = true;
  unsigned firstIdx = 0;
  for (unsigned iP(0); iP<nP; ++iP){
    if (!htmp[iP] || htmp[iP]->Integral()<1) {
      std::cout << " Histo " <<  htmp[iP]->GetName() << " empty: integral = " << htmp[iP]->Integral() << std::endl;
      continue;
    }
    std::cout << " Overlaying " <<  htmp[iP]->GetName() << " "
	      << htmp[iP]->Integral() << " "
	      << htmp[iP]->Integral(1,htmp[iP]->GetNbinsX())
	      << std::endl;
    htmp[iP]->SetLineColor(myColor(iP));
    htmp[iP]->SetMarkerColor(myColor(iP));
    htmp[iP]->SetMarkerStyle(myMarker(iP));
    htmp[iP]->SetMaximum(minY*0.5);
    htmp[iP]->SetMaximum(maxY*2);
    htmp[iP]->Draw(isFirst?drawOption.c_str() : (drawOption+"same").c_str());
    std::ostringstream histstat;
    histstat << ", Nsel=" << htmp[iP]->Integral();
    leg->AddEntry(htmp[iP],(leglabel[iP]+histstat.str()).c_str(),"P");
    if (isFirst) firstIdx = iP;
    isFirst = false;
  }

  leg->Draw("same");
  TLatex lat;
  lat.DrawLatexNDC(0.01,0.95,buf);
  cut += (cut.size()>0?" && ":"")+aPlot.varDen[firstIdx]+">0";
  
  if (cut.size()>0 && cut.find("1>0")==cut.npos){
    lat.SetTextSize(0.03);
    lat.DrawLatexNDC(0.3,0.85,cut.c_str());
  }
  
  myc->Update();
  myc->Print((plotDir+"/"+varShort+cutShort+".pdf").c_str());
  myc->Print((plotDir+"/"+varShort+cutShort+".png").c_str());
  
  
};


int getTree(std::string filePath,
	    const unsigned iReg,
	    std::string pteta,
	    bool firstPoint,
	    bool lastPoint,
	    TChain *& treeLC){
  
  const unsigned nRuns = 20;
  const unsigned nF = 1;
  const bool isDebug = false;
  //std::string regs[nF] = {"/ChargedPionsFromVtx","/ChargedPionsFromVtxWithPU"};
  std::string regs[2] = {reg[iReg],(reg[iReg]+"WithPU").c_str()};
  
  const unsigned nIter = 4;
  std::string iters[2][nIter] = {
    //{"Sim","TrkEM","EM","Trk","HAD","EMAM","HADAM"},
    //{"Sim","TrkEM","EM","Trk","HAD","EMAM","HADAM"}
    {"SimFromCP","Merge","CLUE3DHigh","CLUE3DLow"},
    {"SimFromCP","Merge","CLUE3DHigh","CLUE3DLow"}
  };
  //std::string filePath = "D49_AllTracksters";
  

  TChain *tree[2][nIter+1];
  for (unsigned iF(0); iF<nF;++iF){
    //if (iF!=0)
    tree[iF][nIter] = new TChain("ticlTree/treeLC");
    for (unsigned iR(0); iR<nRuns; ++iR){
      std::ostringstream infile;
      infile << filePath << regs[iF] << "/";
      infile << "step3ticl_" << pteta
	     << "_run" << iR
	     << "_FlatTracksters.root";
      if (iF==0 && firstPoint) treeLC->AddFile(infile.str().c_str());
      //else
      tree[iF][nIter]->AddFile(infile.str().c_str());
    }
    if (iF==1) treeLC->AddFriend(tree[iF][nIter],("PU_"+pteta).c_str());
    else treeLC->AddFriend(tree[iF][nIter],pteta.c_str());
  }
  for (unsigned iC(0); iC<nIter;++iC){
    for (unsigned iF(0); iF<nF;++iF){
      tree[iF][iC] = new TChain(("ticlTree/TSTree_"+iters[iF][iC]).c_str());
      for (unsigned iR(0); iR<nRuns; ++iR){
	std::ostringstream infile;
	infile << filePath << regs[iF] << "/";
	infile << "step3ticl_" << pteta
	       << "_run" << iR
	       << "_FlatTracksters.root";
	tree[iF][iC]->AddFile(infile.str().c_str());
      }
      if (iF==0) treeLC->AddFriend(tree[iF][iC],(iters[iF][iC]+"_"+pteta).c_str());
      else treeLC->AddFriend(tree[iF][iC],("PU"+iters[iF][iC]+"_"+pteta).c_str());
    }
  }

  /*  TChain *friendTree = new TChain("TruthTree");
  TChain *friendTree2 = new TChain("TruthTree");
  friendTree->AddFile((filePath+"/Truth/"+iters[0][0]+"/"+pteta+"/"+(isDebug?"Debug/":"")+"/TruthTree_"+regShort[iRegion]+".root").c_str());
  if (!doAMiters) friendTree2->AddFile((filePath+"/Truth/"+iters[0][0]+"/"+pteta+"/"+(isDebug?"Debug/":"")+"/TruthTree_"+regShort[iRegion+1]+".root").c_str());
  
  treeLC->AddFriend(friendTree,"TRUTH");
  if (!doAMiters) treeLC->AddFriend(friendTree2,"PUTRUTH");
  */
  TChain *friendTree3 = new TChain("RecoTree");
  friendTree3->AddFile((filePath+"/Reco/"+pteta+"/"+(isDebug?"Debug/":"")+"/RecoTree_"+regShort[iReg]+".root").c_str());
  treeLC->AddFriend(friendTree3,("RECO_"+pteta).c_str());
  
  if (nF==2){
    TChain *friendTree4 = new TChain("RecoTree");
    friendTree4->AddFile((filePath+"/Reco/"+pteta+"/"+(isDebug?"Debug/":"")+"/RecoTree_"+regShort[iReg+1]+".root").c_str());
    treeLC->AddFriend(friendTree4,("PURECO_"+pteta).c_str());
  }
  
  if (!treeLC) {
    std::cout << " problem getting tree with friends." << std::endl;
    return 1;
  }

  std::cout << " TreeLC entries: " << treeLC->GetEntries() << std::endl;

  if (lastPoint){
    //treeLC->GetListOfFriends()->Print();
    TIter next(treeLC->GetListOfFriends());
    std::cout << " -- List of trees added: " << std::endl;
    unsigned idx = 0;
    while (TObject *obj=next()){
      std::cout << obj->GetName() //<< " "
	//<< ((TChain*)obj)->GetTree()->GetEntries()
		<< std::endl ;
      idx++;
    }
  }

  return 0;
  
};

void getResolutions(TChain * treeLC,
		    const unsigned iReg,
		    //std::string pteta,
		    std::string plotDir,
		    std::string cutShort,
		    TH1F* & histE,
		    std::string labelE){

  if (!histE) return;
  
  TCanvas *mycE = new TCanvas("mycE","mycE",1);
  TLatex lat;
  char buf[200];
	       
  mycE->cd();
  gStyle->SetOptStat("eMRuo");
  gPad->SetLogy(1);
  histE->SetLineColor(1);
  histE->SetMarkerColor(1);
  histE->SetMarkerStyle(20);
  histE->Draw("PE");
    
  gStyle->SetOptStat("eMR");
  gStyle->SetOptFit(1111);
  
  histE->Fit("gaus","same");
  TF1 *fitFunc = (TF1*)histE->GetFunction("gaus");
  if (!fitFunc) return;

  lat.SetTextSize(0.05);
  lat.SetTextColor(1);
  sprintf(buf,"Hist #sigma/E=%3.3f",histE->GetRMS()/histE->GetMean());
  lat.DrawLatexNDC(0.15,0.85,buf);	
  
  sprintf(buf,"Fit #sigma/E=%3.3f",fitFunc->GetParameter(2)/fitFunc->GetParameter(1));
  lat.DrawLatexNDC(0.15,0.78,buf);	

  //sprintf(buf,"%s %s",regShort[iReg].c_str(),pteta.c_str());
  sprintf(buf,"%s",regShort[iReg].c_str());
  lat.DrawLatexNDC(0.01,0.95,buf);	
  
  mycE->Update();
  mycE->Print((plotDir+"/Reso_"+labelE+".pdf").c_str());
  mycE->Print((plotDir+"/Reso_"+labelE+".png").c_str());
  
};

int plotSelection(TChain * treeLC,
		  const unsigned iReg,
		  //std::string pteta,
		  std::string filePath,
		  std::string cutStr,
		  std::string cutShort){
  
  SetTdrStyle();
  
  const unsigned nIter = 4;
  std::string iters[nIter] = {"SimFromCP","Merge","CLUE3DHigh","CLUE3DLow"};

  std::ostringstream lPlotDir;
  //lPlotDir << filePath<<"/Validation/" << reg[iReg] << "/" << pteta << "/Plots/";//_nL10/";
  lPlotDir << filePath<<"/Validation/" << reg[iReg] << "/Plots/";//_nL10/";
  
  if (system(("mkdir -p "+lPlotDir.str()).c_str())){
    std::cout << " -- Cannot create output dir..." << lPlotDir.str() << std::endl;
    system(("echo \"-- return value \"$?"));
    return 1;
  }

  if (cutShort.size()>0) cutShort = "_"+cutShort;
  TCanvas *myc = new TCanvas("myc","myc",1);
  myc->SetTopMargin(0.1);
  char buf[500];
  //  sprintf(buf,"%s %s %s",regShort[iReg].c_str(),iter.c_str(),pteta.str().c_str());
  //sprintf(buf,"%s %s",regShort[iReg].c_str(),pteta.c_str());
  sprintf(buf,"%s",regShort[iReg].c_str());

  std::vector<myPlot1D> lVec = makeAllPlots();
  for (unsigned iV(0); iV<lVec.size(); ++iV){
    myPlot1D aP = lVec[iV];
    std::vector<TH1F *> htmp;
    htmp.resize(aP.nPlots,0);
    double minY = 10000;
    double maxY = 0;
    for (unsigned iP(0); iP<aP.nPlots;++iP){
      
      htmp[iP] = makePlot(treeLC,myc,lPlotDir.str(),buf,
			  iP,aP.varNum[iP]+"/"+aP.varDen[iP],aP.varSave,
			  cutStr+(cutStr.size()>0?" && ":"")+aP.varDen[iP]+">0",cutShort,
			  aP.histTitle,
			  aP.nBins,aP.binMin,aP.binMax,aP.logy,
			  aP.drawOpt);
      if (htmp[iP]->GetMaximum()>maxY) maxY =  htmp[iP]->GetMaximum();
      if (htmp[iP]->GetMinimum()<minY) minY =  htmp[iP]->GetMinimum();
      //if (aP.doReso) getResolutions(treeLC,iReg,pteta,lPlotDir.str(),cutShort,htmp[iP],aP.varSave);
      if (aP.doReso) getResolutions(treeLC,iReg,lPlotDir.str(),cutShort,htmp[iP],aP.varSave);
    }
    if (aP.nPlots>1){
      overlayPlots(htmp,aP,minY,maxY,myc,lPlotDir.str(),buf,
		   cutStr,
		   cutShort,
		   "PE");
    }
    
  }
  
  std::vector<myPlot2D> lVec2D = makeAll2DPlots();
  for (unsigned iV(0); iV<lVec2D.size(); ++iV){
    myPlot2D aP = lVec2D[iV];
    myc->cd();
    myc->SetGridx(1);
    myc->SetGridy(1);
    makePlot2D(treeLC,myc,lPlotDir.str(),buf,
	       aP.varY+":"+aP.varX,aP.varSave,
	       cutStr,cutShort,
	       aP.histTitle,
	       aP.nBinsX,aP.binMinX,aP.binMaxX,
	       aP.nBinsY,aP.binMinY,aP.binMaxY,
	       aP.logx,aP.logy,aP.logz,
	       aP.drawOpt);

  }
  
  return 0;
};

int validateTracksters(){

  const bool debug = true;
  
  //std::string filePath = "D49_FineCalo_AMiters";
  std::string filePath = "D49/";

  const unsigned nR = 2;
  const unsigned regIdx[2] = {4,10};

  const unsigned nEeta= 12;
  
  const unsigned nS = 1;
  std::string cutStr[5] = {
    "",
    "TRUTH.eFracAtB_catpipm>=0.99",
    "TRUTH.eFracAtB_catpipm<0.99",
    "(TRUTH.eFracAtB_cate+TRUTH.eFracAtB_catgamma)>0.5",
    "(TRUTH.eFracAtB_catn+TRUTH.eFracAtB_catneHad)>0.1"
    //"TRUTH.nSC_eCut10==0",
    //"TRUTH.nSC_eCut10==1",
    //"TRUTH.nSC_eCut10==2",
    //"TRUTH.nSC_eCut10==3",
    //"TRUTH.nSC_eCut10>=4"
  };
  std::string cutShort[5] = {
    "NoSel",
    "Enriched_pipm",
    "Enriched_notallpipm",
    "Enriched_egamma",
    "Enriched_neHad"
    //    "nSC0",
  };
  
  for (unsigned iR=0; iR< (debug?1:nR); ++iR){
      
    const unsigned iReg = regIdx[iR];
    std::cout << " -- Processing region " << reg[iReg] << std::endl;
    
    std::string EetaStr[12] = {
      "En30_eta17","En60_eta17","En140_eta17","En280_eta17",
      "En40_eta21","En80_eta21","En200_eta21","En400_eta21",
      "En75_eta27","En150_eta27","En375_eta27","En750_eta27",
    };
    
    TChain *treeLC = new TChain("ticlTree/treeLC");  

    //get all trees in a TChain with friends
    bool firstPoint = true;
    bool lastPoint = false;
    for (unsigned ip(0); ip<nEeta; ++ip){  
      if (regIdx[iR]==4 && ip%4==0) continue;
      std::cout << " --- Processing " << EetaStr[ip] << std::endl;
      //if (debug) lastPoint=true;
      getTree(filePath,iReg,EetaStr[ip],firstPoint,lastPoint,treeLC);
      //if (debug) break;
      firstPoint = false;
      if (ip==nEeta-2) lastPoint = true;
    }

    for (unsigned iS(0);iS<nS;++iS){
      //plotSelection(treeLC,iReg,EetaStr[ip],filePath,cutStr[iS],cutShort[iS]);
      plotSelection(treeLC,iReg,filePath,cutStr[iS],cutShort[iS]);
      //return 1;
    }
      
  }//loop on reg
  
  return 0;
}
