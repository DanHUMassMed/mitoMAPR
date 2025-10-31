// =========================
// Configurable Parameters
// =========================
blocksize = 127;      // Controls the local region size for CLAHE; increase for smoother contrast, decrease for finer local detail.
histogramBins = 256;  // Number of bins for histogram equalization; higher values give finer intensity resolution, lower smooths contrast.
maxSlope = 3;         // Limits contrast amplification in CLAHE; raise to enhance contrast more strongly, lower to reduce noise boosting.
unsharpRadius = 2;    // Defines the blur radius for the Unsharp Mask; larger values sharpen broader edges, smaller sharpen fine detail.
unsharpMask = 0.60;   // Strength of sharpening applied; increase for crisper images, decrease to avoid halos/artifacts.
medianRadius = 2;     // Radius of median filter for noise reduction; higher values smooth more but risk losing small features.
scaleBarHeight = 4;   // Thickness of the scale bar in pixels; increase for a bolder bar, decrease for a thinner appearance.
scaleBarFont = 14;    // Font size of the scale bar label; larger for readability, smaller for minimal overlay.
scaleBarColor = "White";  // Foreground color of the scale bar; adjust for best contrast with image background.
scaleBarBG = "Black";     // Background box color behind scale bar text; use to improve readability on busy images.
scaleBarLocation = "[Lower Right]"; // Placement of the scale bar; change to fit image layout and avoid covering key features.
//saveIntermediateFilesDir = ""; 
saveIntermediateFilesDir = "/Users/dan/Code/Image-J/image_processing/Image-work-oct-9/mitomapr_temp/"; 
    // Directory for saving intermediate images; set to "" to disable saving or change path for debugging/reproducibility.


// =========================
// Global Arrays
// =========================
var SampleIdARRAY = newArray();
var ObjectsARRAY = newArray();
var JunctionsArray = newArray();
var JunctionsPerNetworkArray = newArray();
var NetworksARRAY = newArray();
var ObjectLengthARRAY = newArray();
var mitoAreaARRAY = newArray();
var ObjectAreaArray = newArray();
var CoverageArray = newArray();
var CellAreaArray = newArray();

// =========================
// Main Macro
// =========================
macro "MitoMAPR Batch" {
    //dir = getDirectory("Choose a Directory ");
    dir = "/Users/dan/Code/Image-J/image_processing/Image-work-oct-9/111623/let607_004/ch01/"
    processFiles(dir);

    Array.show("Data",
        SampleIdARRAY,
        ObjectsARRAY,
        NetworksARRAY,
        JunctionsPerNetworkArray,
        JunctionsArray,
        ObjectLengthARRAY,
        mitoAreaARRAY,
        ObjectAreaArray,
        CoverageArray,
        CellAreaArray
    );
}

// =========================
// Recursive Directory Walker
// =========================
function processFiles(dir) {
    list = getFileList(dir);
    for (i=0; i<list.length; i++) {
        if (endsWith(list[i], "/"))
            processFiles(dir + list[i]);
        else
            processFile(dir + list[i]);
    }
}

// =========================
// Process Single File
// =========================
function processFile(path) {
    open(path);
    run("Set Scale...", "distance=0 known=0 pixel=1 unit=pixel");

    // Preprocessing
    run("Enhance Local Contrast (CLAHE)", "blocksize=" + blocksize + 
        " histogram=" + histogramBins + " maximum=" + maxSlope + " mask=*None*");
    run("Unsharp Mask...", "radius=" + unsharpRadius + " mask=" + unsharpMask);
    run("Median...", "radius=" + medianRadius);

    run("Duplicate...", "title=TheOne");
    selectWindow("TheOne");

    run("Grays");
    getDimensions(width, height, channels, slices, frames);
    getPixelSize(unit, pixelWidth, pixelHeight);

    // Duplicate for skeleton analysis
    run("Duplicate...", "title=Skeletor");
    selectWindow("Skeletor");
    run("32-bit");
    run("Make Binary");
    run("8-bit");

    // Compute mitochondrial area and coverage
    getStatistics(area, mean, min, max);
    mitoArea = (pixelWidth * pixelHeight * width * height) * (mean / max);
    run("Restore Selection");
    getStatistics(area);
    TotalCellArea = area;
    MitoCoverage = (mitoArea / TotalCellArea) * 100;

    // Skeletonize
    run("Skeletonize");
    run("Red");

    // Overlay scale bar
    selectWindow("TheOne");
    size = round(0.25 * width * pixelWidth);
    run("Scale Bar...", "width=" + size + " height=" + scaleBarHeight +
        " font=" + scaleBarFont + " color=" + scaleBarColor +
        " background=" + scaleBarBG + " location=" + scaleBarLocation +
        " bold overlay");

    // Analyze Skeleton
    selectWindow("Skeletor");
    run("Analyze Skeleton (2D/3D)", "prune=none show display");

    if (!isOpen("Results")) {
        // If Analyze Skeleton produced no results, skip gracefully
        cleanupImages();
        return;
    }

    // Extract results
    rows = nResults;
    ObjectCounts   = getColumn("# Branches");
    JunctionCounts = getColumn("# Junctions");
    saveIntermediateImage("Tagged skeleton", path);
    close("Tagged skeleton");
    saveIntermediateImage("Skeletor", path);
    close("Skeletor");
    saveIntermediateImage("Skeletor-labeled-skeletons", path);
    close("Skeletor-labeled-skeletons");
    close("Results");

    // Branch length results
    IJ.renameResults("Branch information", "Results");
    ObjectLengths = getColumn("Branch length");
    close("Results");

    // Compute metrics
    Objects = ObjectCounts.length;
    Networks = countNetworksForMe(ObjectCounts);
    JunctionPoints = sumArray(JunctionCounts);
    
    if (Networks > 0)
    	JunctionsPerNetwork = round(JunctionPoints / Networks);
	else
    	JunctionsPerNetwork = 0;
    
    
    if (Objects > 0)
    	ObjectArea = mitoArea / Objects;
	else
    	ObjectArea = 0;
    
    ObjectLength = meanArray(ObjectLengths);

    // Append to global arrays
    SampleIdARRAY = Array.concat(SampleIdARRAY, path);
    ObjectsARRAY  = Array.concat(ObjectsARRAY, Objects);
    NetworksARRAY = Array.concat(NetworksARRAY, Networks);
    JunctionsArray = Array.concat(JunctionsArray, JunctionPoints);
    JunctionsPerNetworkArray = Array.concat(JunctionsPerNetworkArray, JunctionsPerNetwork);
    ObjectLengthARRAY = Array.concat(ObjectLengthARRAY, ObjectLength);
    mitoAreaARRAY = Array.concat(mitoAreaARRAY, mitoArea);
    ObjectAreaArray = Array.concat(ObjectAreaArray, ObjectArea);
    CoverageArray = Array.concat(CoverageArray, MitoCoverage);
    CellAreaArray = Array.concat(CellAreaArray, TotalCellArea);

    cleanupImages();
}

// =========================
// Helper Functions
// =========================

function saveIntermediateImage(windowTitle, originalPath) {
    if (saveIntermediateFilesDir == "") return; // do nothing if blank

    // Check if the directory exists; if not, create it
    if (!File.exists(saveIntermediateFilesDir)) {
        File.makeDirectory(saveIntermediateFilesDir);
    }


    // Construct the save path: <dir>/<windowTitle>_<originalName>.tif
    // Get the original file name without path
    parts = split(originalPath, "/");
    originalFileName = parts[parts.length - 1]; // e.g., "image1.tif"
    rootName = replace(originalFileName, ".tif", ""); // remove extension

    // Combine prefix (windowTitle) and root name
    savePath = saveIntermediateFilesDir + "/" + windowTitle + "_" + rootName + ".tif";

	//print("Processing file:", windowTitle);
	// Save as TIFF
    selectWindow(windowTitle);
    saveAs("Tiff", savePath);
}

function sumArray(data) {
    total = 0;
    for (i=0; i<data.length; i++) total += data[i];
    return total;
}

function meanArray(data) {
    if (data.length == 0) return 0;
    return sumArray(data) / data.length;
}

function countNetworksForMe(data) {
    total = 0;
    for (i=0; i<data.length; i++) {
        if (data[i] > 1) total++;
    }
    return total;
}

function getColumn(columnName) {
    rows = nResults;
    values = newArray(rows);
    for (i=0; i<rows; i++) {
        values[i] = getResult(columnName, i);
    }
    return values;
}

function cleanupImages() {
    titles = getList("image.titles");
    for (i=0; i<titles.length; i++) {
        selectWindow(titles[i]);
        close();
    }
}

