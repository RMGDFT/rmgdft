#include <iostream>
#include <fstream>
#include <sstream>
#include <iterator>
#include <string>
#include <cfloat>
#include <climits>
#include <unordered_map>
#include <boost/property_tree/ptree.hpp>
#include <boost/property_tree/xml_parser.hpp>
#include <boost/algorithm/string.hpp>
#include <boost/algorithm/string/classification.hpp>
#include <filesystem>
#include <boost/lexical_cast.hpp>
#include "rmg_grid.h"
#include "transition.h"

#include "const.h"
#include "rmgtypedefs.h"
#include "params.h"
#include "typedefs.h"
#include "rmg_error.h"
#include "CheckValue.h"
#include "RmgException.h"
#include "RmgInputFile.h"
#include "InputOpts.h"



void ReadInit(char *meta, CONTROL& lc, PE_CONTROL& pelc, std::unordered_map<std::string, InputKey *>& InputMap)
{

    char *meta1;
#if (defined(_WIN32) || defined(_WIN64))
    meta1 = new char[MAX_PATH];
    // On Windows if the input file does not begin with a drive letter, ./ or .\ then we
    // add a ./
    std::filesystem::path p{meta};
    //std::cout << "PREFERRED = " << p.make_preferred() << std::endl;
    std::filesystem::path np{p.make_preferred()};
    std::strncpy(meta1, np.string().c_str(), MAX_PATH);
#else
    meta1 = meta;
#endif

    if(!std::filesystem::exists(meta1) )
    {
        int my_rank;
        MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);
        if(my_rank == 0) std::cout << "\nInput file not found. Using default path and input.\n" << std::endl; 
        std::strncpy(pelc.image_path[0], "./", sizeof(pelc.image_path[0]));
        std::strncpy(pelc.image_path[0], "", sizeof(pelc.image_path[0]));
        std::strncpy(pelc.image_input[0], "input", sizeof(pelc.image_input[0]));
        pelc.images = 1;
        pelc.image_npes[0] = pelc.total_npes;
        lc.images_per_node = 1;
        return;
    }

    RmgInputFile If(meta1, InputMap, MPI_COMM_WORLD);

    If.RegisterInputKey("num_images", &pelc.images, 1, INT_MAX, 1,
                     CHECK_AND_TERMINATE, OPTIONAL,
                     "number of images to use",
                     "num_images must be a positive integer.");

    If.RegisterInputKey("image_per_node", &ct.images_per_node, 1, INT_MAX, 1,
                     CHECK_AND_TERMINATE, OPTIONAL,
                     "number of images per node",
                     "image_per_node must be a positive integer.");

    std::string ImageInfo;
    If.RegisterInputKey("image_infos", &ImageInfo, "",
                     CHECK_AND_FIX, OPTIONAL,
                     "Image information.\n",
                     "You must provide information for at least 1 image.");

    If.RegisterInputKey("spin_polarization", &lc.spin_polarization, false,
                         "Spin polarized calculation.");

    If.RegisterInputKey("max_neb_steps", &lc.max_neb_steps, 0, 1000, 1,
                     CHECK_AND_FIX, OPTIONAL,
                     "Number of rmg \"restart like\" (NEB/exchange/ARTs) steps to perform",
                     "max_neb_steps must lie in the range (0,1000). Resetting to the default value of 1.");
    If.RegisterInputKey("neb_spring_constant", &lc.neb_spring_constant, 0.00, 3.0, 0.1,
                     CHECK_AND_TERMINATE, OPTIONAL,
                     "Spring constant between the NEB images. ",
                     "neb_spring_constant must be in the range (0.0, 3.0). ");

    If.RegisterInputKey("calculation_mode", NULL, &lc.forceflag, "Quench Electrons",
                     CHECK_AND_TERMINATE, OPTIONAL, calculation_mode,
                     "Type of calculation to perform. ",
                     "calculation_mode not available. ", CONTROL_OPTIONS);

    If.RegisterInputKey("input_file_initial_image", &lc.input_initial, "image_initial/input",
                     CHECK_AND_FIX, OPTIONAL,
                     "Input file for initial state of NEB relax ",
                     "", CONTROL_OPTIONS);
    If.RegisterInputKey("input_file_final_image", &lc.input_final, "image_final/input",
                     CHECK_AND_FIX, OPTIONAL,
                     "Input file for final state of NEB relax ",
                     "", CONTROL_OPTIONS);

    If.RegisterInputKey("totale_initial_image", &lc.totale_initial, -DBL_MAX, DBL_MAX, 1.0,
            CHECK_AND_FIX, OPTIONAL,
            "Total energy of the inital state during NEB relax in unit of Ha ", "");
    If.RegisterInputKey("totale_final_image", &lc.totale_final, -DBL_MAX, DBL_MAX, 1.0,
            CHECK_AND_FIX, OPTIONAL,
            "Total energy of the final state during NEB relax in unit of Ha ", "");

    If.LoadInputKeys();

    if(lc.spin_polarization) lc.spin_flag = true;

    int num_image = 0;
    int tot_pe = 0;
    std::vector<std::string> Images;
    std::string line_delims = "\r\n^";
    std::string whitespace_delims = " \t";

    if(ImageInfo.size() > 0) {
        boost::algorithm::split( Images, ImageInfo, boost::is_any_of(line_delims), boost::token_compress_on );
        for (auto it = Images.begin(); it != Images.end(); ++it) {
            std::string image_line = *it;
            boost::trim_if(image_line, boost::algorithm::is_any_of(" \t"));
            std::vector<std::string> fields;
            boost::algorithm::split( fields, image_line, boost::is_any_of(whitespace_delims), boost::token_compress_on );
            std::strncpy(pelc.image_path[num_image], fields[0].c_str(), sizeof(pelc.image_path[num_image]));
            std::strncpy(pelc.image_input[num_image], fields[1].c_str(), sizeof(pelc.image_input[num_image]));
            pelc.image_npes[num_image] = std::atoi(fields[2].c_str());
            tot_pe += pelc.image_npes[num_image];
            num_image++;
        }
    }

    if(num_image == 0) 
    {
        tot_pe = pelc.total_npes;
        std::strcpy(pelc.image_path[0],  "./");
        std::strcpy(pelc.image_path[0],  "");
        std::strcpy(pelc.image_input[0] , meta1);
        pelc.image_npes[0] = pelc.total_npes;
        num_image = 1;
    }
    
    
    if(tot_pe != pelc.total_npes) 
    {
        throw RmgFatalException() << "\n require " << tot_pe << " npes != from job/pe_kpoint " << pelc.total_npes;
    }
    if(num_image != pelc.images) 
    {
        throw RmgFatalException() << "\n number of image and image info not consistent";
    }
    if(pelc.images > MAX_IMGS)
    {
        throw RmgFatalException() << "\n number of image " << pelc.images << " > " << MAX_IMGS << " MAX_IMGS";
    }

    if(pelc.images % ct.images_per_node != 0)
    {
        throw RmgFatalException() << "\nyou are crazy to use the multiple image per node feature"; 
    }
    if(ct.images_per_node >1 )
    {
        for(int i = 1; i < pelc.images; i++) 
            if(pelc.image_npes[i] != pelc.image_npes[0])
            {
                throw RmgFatalException() << "\n image " << pelc.image_npes[i] << " has different NPES " << pelc.image_npes[0];
            }
    }

#if (defined(_WIN32) || defined(_WIN64))
    delete [] meta1;
#endif
}

