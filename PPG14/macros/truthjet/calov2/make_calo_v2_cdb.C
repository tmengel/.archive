#ifndef __MAKE_CALO_V2_CDB_C__
#define __MAKE_CALO_V2_CDB_C__

#include <cdbobjects/CDBTTree.h>

#include <sphenixnpc/CDBUtils.h>

#include <ffamodules/CDBInterface.h>

#include <phool/recoConsts.h>

R__LOAD_LIBRARY(libffamodules.so)

R__LOAD_LIBRARY(libsphenixnpc.so)

R__LOAD_LIBRARY(libphool.so)

R__LOAD_LIBRARY(libcdbobjects.so)

// void make_calo_v2_cdb()
// {

//   std::string filename = "/sphenix/user/tmengel/JSTG-TF-03/macros/calov2/calov2_hijingrun31_mb_proj.root";
//   TFile *fin = new TFile(filename.c_str(),"r");

//   TProfile *hp = (TProfile*) fin->Get("hp_v2_calo_cent");
//   TString cdb_name = "cdb_calo_run31_mbhijing_v2.root";

//   CDBTTree *cdbttree = new CDBTTree(cdb_name.Data());
//   int hold = 0;
//   for (int i=0; i<hp->GetNbinsX(); i++)
//     {

//       if (hp->GetBinContent(i+1) < 0.01 && i > 40) hold = 1;
//       if (hold)
// 	{
// 	  cdbttree->SetFloatValue(i,"jet_calo_v2",0);
// 	}
//       else
// 	{
// 	  cdbttree->SetFloatValue(i,"jet_calo_v2",hp->GetBinContent(i+1));
// 	}
//     }

//   cdbttree->Commit();
//   cdbttree->Print();
//   cdbttree->WriteCDBTTree();

//   delete cdbttree;
// }

int make_calo_v2_cdb( 
  const std::string & infile = "/sphenix/user/tmengel/JSTG-TF-03/macros/calov2/calov2_hijingrun31_mb_proj.root",
  const std::string & cdb_name = "cdb_calo_run31_mbhijing_v2.root"
)
{


  auto fin = TFile::Open( infile.c_str(), "READ" );
  if ( !fin || !fin -> IsOpen() ) 
  {
      std::cerr << "Error: Could not open input file: " << infile << std::endl;
      return -1;
  }

  auto hp = (TProfile*) fin -> Get("hp_v2_calo_cent");
  if ( !hp ) 
  {
      std::cerr << "Error: Could not find hp_v2_calo_cent in file: " << infile << std::endl;
      fin -> Close();
      return -1;
  }

  auto * cbdtree = new CDBTTree( cdb_name.c_str() );
  for ( int ix = 1; ix <= hp->GetNbinsX(); ++ix )
  {
    float value = hp -> GetBinContent( ix );
    if ( value < 0.01 && ix > 40 ) 
    {
      value = 0;
    }
    cbdtree -> SetFloatValue( ix - 1, "jet_calo_v2", value ); 
  }
  
  int hold = 0;

  // for (int i=0; i<hp->GetNbinsX(); i++)
  {
    if ( hp->GetBinContent(i+1) < 0.01 && i > 40) hold = 1;
    if (hold)
    {
      cdbttree->SetFloatValue(i,"jet_calo_v2",0);
    }
    else
    {
      cdbttree->SetFloatValue(i,"jet_calo_v2",hp->GetBinContent(i+1));
    }
  }

  cdbttree->Commit();
  cdbttree->Print();
  cdbttree->WriteCDBTTree();

  delete cdbttree;
}

#endif // __MAKE_CALO_V2_CDB_C__