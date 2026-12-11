#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <filesystem>
#include <algorithm>
#include <cstring>
#include <cstdio>
#include <cstdlib>

namespace fs = std::filesystem;

// Helper function to get file size
long long getfilesize(FILE *fp)
{
    fseek(fp, 0, SEEK_END);
    long long size = ftell(fp);
    fseek(fp, 0, SEEK_SET);
    return size;
}

// Your existing function
char *ReadReferenceGenome(std::string ReferenceFile, long &GenomeLength)
{
    const int ReadLnLen = 10000;
    
    char *cstr = new char[ReferenceFile.length() + 1];
    strcpy(cstr, ReferenceFile.c_str());

    FILE *FP;
    FP = fopen(cstr, "r");
    
    if (!FP) {
        std::cerr << "Error opening file: " << ReferenceFile << std::endl;
        delete[] cstr;
        GenomeLength = 0;
        return nullptr;
    }

    long long fsize = getfilesize(FP);

    char lineContent[ReadLnLen];
    long ReadCounter = 1;

    char *Buffer = (char *)malloc((fsize + 1) * sizeof(char));
    char *temp = Buffer;

    while (fgets(lineContent, ReadLnLen, (FILE *)FP))
    {
        if (lineContent[0] == '>')
            continue;
        int linelength = strlen(lineContent);

        for (int j = 0; j < linelength; j++)
        {
            char Nucleoid = toupper(lineContent[j]);
            if (Nucleoid == 'A' || Nucleoid == 'T' || Nucleoid == 'G' || Nucleoid == 'C' || Nucleoid == 'N')
            {
                *Buffer++ = Nucleoid;
                ReadCounter++;
            }
        }
    }

    *Buffer = '\0';
    GenomeLength = ReadCounter - 1;
    fclose(FP);
    delete[] cstr;
    return temp;
}

int main(int argc, char* argv[])
{
    std::vector<std::string> ReferenceGenomes;
    // Arguments (optional): [references_dir] [output_csv]
    std::string references_dir = (argc > 1) ? std::string(argv[1]) : std::string("references");
    std::string output_csv = (argc > 2) ? std::string(argv[2]) : std::string("all_reference_genome_lengths.csv");

    std::cout << "=== Reference Genome Length Extractor ===" << std::endl;
    std::cout << "Directory: " << references_dir << std::endl << std::endl;

    try {
        // Check if directory exists
        if (!fs::exists(references_dir)) {
            std::cerr << "ERROR: Directory does not exist: " << references_dir << std::endl;
            return 1;
        }
        
        if (!fs::is_directory(references_dir)) {
            std::cerr << "ERROR: Path is not a directory: " << references_dir << std::endl;
            return 1;
        }
        
        // Iterate through directory and collect .fna files
        std::cout << "Scanning directory for .fna files..." << std::endl;
        for (const auto& entry : fs::directory_iterator(references_dir)) {
            if (entry.is_regular_file()) {
                std::string filename = entry.path().filename().string();
                // Check if file has .fna extension
                if (filename.size() >= 4 && 
                    filename.substr(filename.size() - 4) == ".fna") {
                    ReferenceGenomes.push_back(entry.path().string());
                }
            }
        }
        
        // Sort the paths for consistent ordering
        std::sort(ReferenceGenomes.begin(), ReferenceGenomes.end());
        
        std::cout << "Found " << ReferenceGenomes.size() << " reference genomes" << std::endl;
        std::cout << std::endl;
        
        if (ReferenceGenomes.empty()) {
            std::cerr << "ERROR: No .fna files found in directory!" << std::endl;
            return 1;
        }
        
    } catch (const fs::filesystem_error& e) {
        std::cerr << "Filesystem error: " << e.what() << std::endl;
        return 1;
    }

    // Open CSV file for writing
    std::ofstream csv_file(output_csv);
    if (!csv_file.is_open()) {
        std::cerr << "ERROR: Cannot open output CSV file: " << output_csv << std::endl;
        return 1;
    }

    // Write CSV header
    csv_file << "Genome,GenomeLength" << std::endl;

    std::cout << "Processing genomes and extracting lengths..." << std::endl;
    std::cout << "--------------------------------------------" << std::endl;

    // Process each reference genome
    int processed_count = 0;
    int total_count = ReferenceGenomes.size();
    
    for (const std::string& genome_path : ReferenceGenomes) {
        long genome_length = 0;
        
        // Extract just the filename (without path)
        std::string genome_name = fs::path(genome_path).filename().string();
        
        std::cout << "[" << (processed_count + 1) << "/" << total_count << "] Processing: " << genome_name << "..." << std::flush;
        
        // Read the genome and get its length
        char* genome_data = ReadReferenceGenome(genome_path, genome_length);
        
        if (genome_data == nullptr) {
            std::cout << " FAILED!" << std::endl;
            csv_file << genome_name << ",ERROR" << std::endl;
        } else {
            std::cout << " Length: " << genome_length << " bp" << std::endl;
            
            // Write to CSV
            csv_file << genome_name << "," << genome_length << std::endl;
            
            // Free the allocated memory
            free(genome_data);
        }
        
        processed_count++;
    }

    csv_file.close();
    
    std::cout << std::endl;
    std::cout << "============================================" << std::endl;
    std::cout << "Processing complete!" << std::endl;
    std::cout << "Total genomes processed: " << processed_count << std::endl;
    std::cout << "Results saved to: " << output_csv << std::endl;
    std::cout << "============================================" << std::endl;

    return 0;
}
