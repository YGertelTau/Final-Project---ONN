//
//:  Blink_SDK_C_wrapper for programming languages that can interface with DLLs
//
//   (c) Copyright Meadowlark Optics 2017, All Rights Reserved.


#ifndef BLINK_C_WRAPPER_H_
#define BLINK_C_WRAPPER_

#ifdef BLINK_C_WRAPPER_EXPORTS
#define BLINK_C_WRAPPER_API __declspec(dllexport)
#else
#define BLINK_C_WRAPPER_API __declspec(dllimport)
#endif


#ifdef __cplusplus
extern "C" { /* using a C++ compiler */
#endif

	BLINK_C_WRAPPER_API void Create_SDK();
	BLINK_C_WRAPPER_API void Delete_SDK();

	BLINK_C_WRAPPER_API int GetSLMFound();
	BLINK_C_WRAPPER_API int GetNumCOMsFound();
	BLINK_C_WRAPPER_API int GetNumDisplaysFound();
	BLINK_C_WRAPPER_API int GetDisplayName(int CurrentDisplay, const wchar_t* DisplayName);
	BLINK_C_WRAPPER_API int Write_image(int CurrentDisplay, unsigned char* image_data, int is_8_bit);

	BLINK_C_WRAPPER_API int CreateRenderWindow(int CurrentDisplay);
	BLINK_C_WRAPPER_API void CloseRenderWindow(int CurrentDisplay);
	BLINK_C_WRAPPER_API int GetRenderWindowStatus(int CurrentDisplay);
	BLINK_C_WRAPPER_API void MoveDisplay(int CurrentDisplay, int NewDisplay);

	BLINK_C_WRAPPER_API int Get_Height();
	BLINK_C_WRAPPER_API int Get_Width();
	BLINK_C_WRAPPER_API int Get_Depth(int board);
	BLINK_C_WRAPPER_API int GetMaxFrameRate(int board);

	BLINK_C_WRAPPER_API int GetComPort(int board, const wchar_t* ComPort);
	BLINK_C_WRAPPER_API int GetLUTFileName(int board, const wchar_t* LUTFileName);
	BLINK_C_WRAPPER_API int Load_lut(int board, char* file_path);
	BLINK_C_WRAPPER_API int Store_lut(int board);

	BLINK_C_WRAPPER_API double Get_SLMVCom(int board);
	BLINK_C_WRAPPER_API double Get_SLMTemp(int board);

	BLINK_C_WRAPPER_API int GetChannel(int board);
	BLINK_C_WRAPPER_API int Set_channel(int board, int channel);

	//1920 x 1152 only
	BLINK_C_WRAPPER_API int SetPostRampSlope(int board, unsigned int postRampSlope);
	BLINK_C_WRAPPER_API int SetPreRampSlope(int board, unsigned int preRampSlope);

	// static image functions available on the 19x12 only
	BLINK_C_WRAPPER_API int GetStaticImageSupported(int board);
	BLINK_C_WRAPPER_API int Resync(int board);
	BLINK_C_WRAPPER_API int CaptureImage(int board, int Frame);
	BLINK_C_WRAPPER_API int RecallFrame(int board, int Frame);
	BLINK_C_WRAPPER_API int EnableLiveHDMI(int board);

#ifdef __cplusplus
}
#endif

#endif //BLINK_C_WRAPPER_